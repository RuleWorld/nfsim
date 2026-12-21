/*
 * energyPattern.cpp
 *
 * Implementation of the Sekar energy rule expansion algorithm.
 *
 * The expansion works by:
 * 1. Identifying energy patterns that overlap with the reaction center
 *    (Corollary 3.3-43: only these contribute to ΔG)
 * 2. Enumerating distinct reaction-center embeddings (including concrete
 *    site assignments for repeated/equivalent component names) and
 *    extracting their context conditions (bond with partner/states,
 *    internal state, explicit unbound, compartment)
 * 3. Enumerating all mutually consistent combinations of context conditions
 * 4. Evaluating ΔG via logical AND conjunction of all conditions per embedding
 * 5. Producing conventional rules with exact Arrhenius rates and constraints
 */

#include "energyPattern.hh"
#include "NFcore.hh"
#include <iostream>
#include <sstream>
#include <algorithm>
#include <stdexcept>
#include <utility>

using namespace NFcore;
using namespace std;

namespace {

struct ConditionKey {
    int reactantIdx = 0;
    int kind = 0; // 0=Bond, 1=State, 2=Unbound, 3=Compartment
    bool isCenterSite = false;
    std::string molType;
    std::string compName;
    std::string stateValue;
    std::string partnerType;
    std::string partnerComp;
    std::vector<std::pair<std::string, std::string> > partnerStates;
    std::string partnerCompartment;

    bool operator<(const ConditionKey &o) const {
        return std::tie(reactantIdx, kind, isCenterSite, molType, compName, stateValue,
                        partnerType, partnerComp, partnerStates, partnerCompartment) <
               std::tie(o.reactantIdx, o.kind, o.isCenterSite, o.molType, o.compName, o.stateValue,
                        o.partnerType, o.partnerComp, o.partnerStates, o.partnerCompartment);
    }
    bool operator==(const ConditionKey &o) const {
        return std::tie(reactantIdx, kind, isCenterSite, molType, compName, stateValue,
                        partnerType, partnerComp, partnerStates, partnerCompartment) ==
               std::tie(o.reactantIdx, o.kind, o.isCenterSite, o.molType, o.compName, o.stateValue,
                        o.partnerType, o.partnerComp, o.partnerStates, o.partnerCompartment);
    }
};

ConditionKey makeConditionKey(const ContextCondition &cc) {
    ConditionKey key;
    key.reactantIdx = cc.reactantIdx;
    key.kind = static_cast<int>(cc.kind);
    key.isCenterSite = cc.isCenterSite;
    key.molType = cc.molType;
    key.compName = cc.compName;
    key.stateValue = cc.stateValue;
    key.partnerType = cc.partnerType;
    key.partnerComp = cc.partnerComp;
    key.partnerStates = cc.partnerStates;
    key.partnerCompartment = cc.partnerCompartment;
    std::sort(key.partnerStates.begin(), key.partnerStates.end());
    return key;
}

// Validate that `ep` is faithfully representable by 1-hop context conditions
// around `centerMols` (and optional `centerBondIdx`). Rejects multi-hop chains
// (>1 bond from the reaction center), cycles/rings involving center neighbors
// or extra bonds between center molecules, self-bonds, disconnected molecules,
// and non-center bond/unbound constraints that 1-hop expansion cannot enforce.
bool isEnergyPattern1HopAcyclicForCenter(
    const EnergyPatternInfo &ep,
    const std::set<int> &centerMols,
    int centerBondIdx,
    std::string *reason = nullptr) {
    const int nMols = static_cast<int>(ep.molecules.size());
    std::vector<int> bondDegree(static_cast<std::size_t>(nMols), 0);
    std::vector<int> centerNeighbor(static_cast<std::size_t>(nMols), -1);

    for (int bi = 0; bi < static_cast<int>(ep.bonds.size()); ++bi) {
        const auto &b = ep.bonds[static_cast<std::size_t>(bi)];
        if (b.mol1 < 0 || b.mol2 < 0 || b.mol1 >= nMols || b.mol2 >= nMols) {
            if (reason) *reason = "invalid bond endpoint";
            return false;
        }
        if (b.mol1 == b.mol2) {
            if (reason) *reason = "intra-molecule self-bond";
            return false;
        }
        ++bondDegree[static_cast<std::size_t>(b.mol1)];
        ++bondDegree[static_cast<std::size_t>(b.mol2)];
        const bool in1 = centerMols.count(b.mol1) != 0;
        const bool in2 = centerMols.count(b.mol2) != 0;
        if (in1 && in2) {
            if (bi != centerBondIdx) {
                if (reason) *reason = "extra cycle bond between reaction-center molecules";
                return false;
            }
        } else if (!in1 && !in2) {
            if (reason) *reason = "multi-hop (>1 bond from reaction center) or cycle bond";
            return false;
        } else if (in1 && !in2) {
            if (centerNeighbor[static_cast<std::size_t>(b.mol2)] != -1) {
                if (reason) *reason = "cycle/ring closing through shared neighbor";
                return false;
            }
            centerNeighbor[static_cast<std::size_t>(b.mol2)] = b.mol1;
        } else {
            if (centerNeighbor[static_cast<std::size_t>(b.mol1)] != -1) {
                if (reason) *reason = "cycle/ring closing through shared neighbor";
                return false;
            }
            centerNeighbor[static_cast<std::size_t>(b.mol1)] = b.mol2;
        }
    }

    for (int mi = 0; mi < nMols; ++mi) {
        if (centerMols.count(mi) != 0) continue;
        if (bondDegree[static_cast<std::size_t>(mi)] != 1 ||
            centerNeighbor[static_cast<std::size_t>(mi)] < 0) {
            if (reason) *reason = "molecule at distance > 1 from reaction center or disconnected";
            return false;
        }
        const auto &mol = ep.molecules[static_cast<std::size_t>(mi)];
        for (const auto &comp : mol.components) {
            if (comp.isWildcardBound || (comp.isUnbound && comp.stateConstraint.empty())) {
                if (reason) *reason = "bond/unbound constraint on non-center neighbor molecule";
                return false;
            }
            // bngsim: C(a!1,y~P) asks for y in state P and free.  A
            // neighbor's sites reach the expanded rule only as partner
            // states, which keep the state and drop "free", so the pattern
            // was counted with y bound as well.  parseEnergyPatterns() has
            // already dropped "free" on a site nothing can bind.
            if (comp.isUnbound) {
                if (reason) {
                    *reason = "site " + mol.typeName + "." + comp.name +
                        " on a molecule next to the reaction center has a state "
                        "and is written unbound; the expansion can keep the state "
                        "but not the unbound requirement (write " + comp.name +
                        "~" + comp.stateConstraint + "!? if a bond there does not matter)";
                }
                return false;
            }
        }
    }
    return true;
}

void requireEnergyPattern1HopAcyclicForCenter(
    const EnergyPatternInfo &ep,
    const std::set<int> &centerMols,
    int centerBondIdx) {
    std::string reason;
    if (!isEnergyPattern1HopAcyclicForCenter(ep, centerMols, centerBondIdx, &reason)) {
        throw std::runtime_error(
            "Energy rule expansion cannot represent energy pattern '" +
            ep.id + "' (" + reason + ")");
    }
}

// bngsim: an energy pattern whose molecules are not all joined by its own
// bonds (B().C(), or A(b!+).B(a!+)) matches wherever its molecules share a
// complex.  A binding that joins two complexes, or an unbinding that splits
// one, changes its count whether or not the pattern names the sites that
// bind, but findRelevantPatternsForBinding() picks patterns by the sites they
// name, so ΔG left it out and the rates came out wrong with no error.
// Refuse such a pattern for every binding rule.
void requireEnergyPatternsConnectedForBinding(
    const std::vector<EnergyPatternInfo> &patterns) {
    for (const auto &ep : patterns) {
        const std::size_t nMols = ep.molecules.size();
        if (nMols <= 1) continue;
        std::vector<std::size_t> root(nMols);
        for (std::size_t mi = 0; mi < nMols; ++mi) root[mi] = mi;
        auto findRoot = [&root](std::size_t mi) {
            while (root[mi] != mi) mi = root[mi] = root[root[mi]];
            return mi;
        };
        for (const auto &b : ep.bonds) {
            if (b.mol1 < 0 || b.mol2 < 0 ||
                static_cast<std::size_t>(b.mol1) >= nMols ||
                static_cast<std::size_t>(b.mol2) >= nMols) continue;
            root[findRoot(static_cast<std::size_t>(b.mol1))] =
                findRoot(static_cast<std::size_t>(b.mol2));
        }
        const std::size_t first = findRoot(0);
        for (std::size_t mi = 1; mi < nMols; ++mi) {
            if (findRoot(mi) != first) {
                throw std::runtime_error(
                    "Energy rule expansion cannot represent energy pattern '" +
                    ep.id + "' (molecules not all joined by bonds, which the "
                    "expansion cannot count for a binding rule; NFsim refuses "
                    "such a pattern for every binding rule in the model)");
            }
        }
    }
}

struct CenterEmbedding {
    int patternIndex = -1;
    double sign = 1.0; // +1.0 formed/gained, -1.0 broken/lost
    std::vector<ContextCondition> rawConditions;
    std::uint64_t requiredMask = 0;
};

// Enumerate all injective mappings from `mol.components` to concrete component
// names on `mt`, keeping `centerCompIdx` fixed to `runtimeCenterSite`.
// When `mt == nullptr` (e.g., standalone unit tests without a System), each
// component simply maps to its own name.
void enumerateConcreteMoleculeAssignments(
    const EpMolecule &mol,
    int centerCompIdx,
    const MoleculeType *mt,
    const std::string &runtimeCenterSite,
    std::vector<std::vector<std::string> > &outAssignments) {
    outAssignments.clear();
    const int nComps = static_cast<int>(mol.components.size());
    std::vector<std::string> current(static_cast<std::size_t>(nComps));
    std::set<std::string> used;

    if (centerCompIdx >= 0 && centerCompIdx < nComps) {
        const std::string centerConcrete = !runtimeCenterSite.empty()
            ? runtimeCenterSite
            : mol.components[static_cast<std::size_t>(centerCompIdx)].name;
        current[static_cast<std::size_t>(centerCompIdx)] = centerConcrete;
        used.insert(centerConcrete);
    }

    if (mt == nullptr) {
        for (int ci = 0; ci < nComps; ++ci) {
            if (ci == centerCompIdx) continue;
            current[static_cast<std::size_t>(ci)] = mol.components[static_cast<std::size_t>(ci)].name;
        }
        outAssignments.push_back(std::move(current));
        return;
    }

    // Build candidate concrete names for each non-center component.
    std::vector<std::vector<std::string> > candidates(static_cast<std::size_t>(nComps));
    for (int ci = 0; ci < nComps; ++ci) {
        if (ci == centerCompIdx) continue;
        const std::string &patName = mol.components[static_cast<std::size_t>(ci)].name;
        if (mt->isEquivalentComponent(patName)) {
            int *eqCompIdx = nullptr;
            int nEq = 0;
            mt->getEquivalencyClass(eqCompIdx, nEq, patName);
            for (int k = 0; k < nEq; ++k) {
                candidates[static_cast<std::size_t>(ci)].push_back(
                    mt->getComponentName(eqCompIdx[k]));
            }
        } else {
            candidates[static_cast<std::size_t>(ci)].push_back(patName);
        }
    }

    std::function<void(int)> dfs = [&](int ci) {
        while (ci < nComps && ci == centerCompIdx) ++ci;
        if (ci >= nComps) {
            outAssignments.push_back(current);
            return;
        }
        for (const auto &concreteName : candidates[static_cast<std::size_t>(ci)]) {
            if (used.count(concreteName) != 0) continue;
            used.insert(concreteName);
            current[static_cast<std::size_t>(ci)] = concreteName;
            dfs(ci + 1);
            used.erase(concreteName);
        }
    };
    dfs(0);
}

// Extract all context conditions on a single molecule `mi` in `ep` using concrete
// component names from `concreteCompNames`.
// For a Binding center (`centerIsStateChange == false`), keep state constraints
// on `centerCompIdx` while skipping its center bond/unbound constraint.
// For a StateChange center (`centerIsStateChange == true`), keep bond/unbound
// constraints on `centerCompIdx` while skipping its state constraint.
void extractMoleculeContextConditions(
    const EnergyPatternInfo &ep,
    int mi,
    int reactantIdx,
    int centerCompIdx,
    int otherCenterMolIdx,
    bool centerIsStateChange,
    const std::vector<std::string> &concreteCompNames,
    std::vector<ContextCondition> &out) {
    const EpMolecule &mol = ep.molecules[static_cast<std::size_t>(mi)];
    if (!mol.compartment.empty()) {
        ContextCondition compCond;
        compCond.kind = ContextCondition::Kind::Compartment;
        compCond.molType = mol.typeName;
        compCond.reactantIdx = reactantIdx;
        compCond.stateValue = mol.compartment;
        out.push_back(std::move(compCond));
    }
    for (int ci = 0; ci < static_cast<int>(mol.components.size()); ++ci) {
        const auto &comp = mol.components[static_cast<std::size_t>(ci)];
        const bool isCenter = (ci == centerCompIdx);
        const std::string &concreteName = concreteCompNames[static_cast<std::size_t>(ci)];

        if ((!isCenter || !centerIsStateChange) && !comp.stateConstraint.empty()) {
            ContextCondition sc;
            sc.kind = ContextCondition::Kind::State;
            sc.molType = mol.typeName;
            sc.reactantIdx = reactantIdx;
            sc.compName = concreteName;
            sc.isCenterSite = isCenter;
            sc.stateValue = comp.stateConstraint;
            out.push_back(std::move(sc));
        }

        if (!isCenter || centerIsStateChange) {
            if (comp.isBound) {
                ContextCondition bc;
                bc.kind = ContextCondition::Kind::Bond;
                bc.molType = mol.typeName;
                bc.reactantIdx = reactantIdx;
                bc.compName = concreteName;
                bc.isCenterSite = isCenter;

                if (!comp.isWildcardBound) {
                    int partnerMolIdx = -1;
                    int partnerCompIdx = -1;
                    for (const auto &bond : ep.bonds) {
                        if (bond.mol1 == mi && bond.comp1 == ci) {
                            partnerMolIdx = bond.mol2;
                            partnerCompIdx = bond.comp2;
                            break;
                        }
                        if (bond.mol2 == mi && bond.comp2 == ci) {
                            partnerMolIdx = bond.mol1;
                            partnerCompIdx = bond.comp1;
                            break;
                        }
                    }
                    if (partnerMolIdx >= 0 && partnerMolIdx != otherCenterMolIdx &&
                        static_cast<std::size_t>(partnerMolIdx) < ep.molecules.size()) {
                        const auto &partnerMol = ep.molecules[static_cast<std::size_t>(partnerMolIdx)];
                        bc.partnerType = partnerMol.typeName;
                        bc.partnerCompartment = partnerMol.compartment;
                        if (partnerCompIdx >= 0 &&
                            static_cast<std::size_t>(partnerCompIdx) < partnerMol.components.size()) {
                            bc.partnerComp = partnerMol.components[static_cast<std::size_t>(partnerCompIdx)].name;
                        }
                        for (const auto &pComp : partnerMol.components) {
                            if (!pComp.stateConstraint.empty()) {
                                bc.partnerStates.emplace_back(pComp.name, pComp.stateConstraint);
                            }
                        }
                        std::sort(bc.partnerStates.begin(), bc.partnerStates.end());
                    } else if (partnerMolIdx == otherCenterMolIdx) {
                        continue;
                    }
                }
                out.push_back(std::move(bc));
            } else if (comp.isUnbound && (!isCenter || centerIsStateChange)) {
                // bngsim: for a state change, a pattern that writes the
                // changing site unbound (A(y~P)) holds only while the site is
                // free; dropping this counted it on a bound site too.
                ContextCondition uc;
                uc.kind = ContextCondition::Kind::Unbound;
                uc.molType = mol.typeName;
                uc.reactantIdx = reactantIdx;
                uc.compName = concreteName;
                uc.isCenterSite = isCenter;
                out.push_back(std::move(uc));
            }
        }
    }
}

bool isPartnerStateSubset(
    const std::vector<std::pair<std::string, std::string> > &sub,
    const std::vector<std::pair<std::string, std::string> > &sup) {
    for (const auto &kv : sub) {
        if (std::find(sup.begin(), sup.end(), kv) == sup.end()) return false;
    }
    return true;
}

bool isComboContradictory(std::uint64_t combo, const std::vector<ContextCondition> &conditions) {
    const int n = static_cast<int>(conditions.size());
    for (int i = 0; i < n; ++i) {
        const bool metI = ((combo >> i) & std::uint64_t(1)) != 0;
        const auto &ci = conditions[static_cast<std::size_t>(i)];
        for (int j = i + 1; j < n; ++j) {
            const auto &cj = conditions[static_cast<std::size_t>(j)];
            if (ci.reactantIdx != cj.reactantIdx || ci.compName != cj.compName ||
                ci.isCenterSite != cj.isCenterSite) continue;
            const bool metJ = ((combo >> j) & std::uint64_t(1)) != 0;

            if (ci.kind == ContextCondition::Kind::Compartment &&
                cj.kind == ContextCondition::Kind::Compartment) {
                if (metI && metJ && ci.stateValue != cj.stateValue) return true;
                if (metI != metJ && ci.stateValue == cj.stateValue) return true;
            }

            if (ci.kind == ContextCondition::Kind::State &&
                cj.kind == ContextCondition::Kind::State) {
                if (metI && metJ && ci.stateValue != cj.stateValue) return true;
                if (metI != metJ && ci.stateValue == cj.stateValue) return true;
            }

            if (ci.kind == ContextCondition::Kind::Bond &&
                cj.kind == ContextCondition::Kind::Unbound) {
                if (metI && metJ) return true;
                if (!metI && ci.partnerType.empty() && !metJ) return true;
            }
            if (ci.kind == ContextCondition::Kind::Unbound &&
                cj.kind == ContextCondition::Kind::Bond) {
                if (metI && metJ) return true;
                if (!metJ && cj.partnerType.empty() && !metI) return true;
            }

            if (ci.kind == ContextCondition::Kind::Bond &&
                cj.kind == ContextCondition::Kind::Bond) {
                const bool wildI = ci.partnerType.empty();
                const bool wildJ = cj.partnerType.empty();
                if (wildI && !metI && metJ) return true;
                if (wildJ && !metJ && metI) return true;

                if (!wildI && !wildJ && metI && metJ) {
                    if (ci.partnerType != cj.partnerType || ci.partnerComp != cj.partnerComp)
                        return true;
                    if (!ci.partnerCompartment.empty() && !cj.partnerCompartment.empty() &&
                        ci.partnerCompartment != cj.partnerCompartment)
                        return true;
                    for (const auto &psI : ci.partnerStates) {
                        for (const auto &psJ : cj.partnerStates) {
                            if (psI.first == psJ.first && psI.second != psJ.second)
                                return true;
                        }
                    }
                }

                if (!wildI && !wildJ && ci.partnerType == cj.partnerType &&
                    ci.partnerComp == cj.partnerComp) {
                    const bool compIImpliesJ = cj.partnerCompartment.empty() ||
                        ci.partnerCompartment == cj.partnerCompartment;
                    const bool compJImpliesI = ci.partnerCompartment.empty() ||
                        cj.partnerCompartment == ci.partnerCompartment;
                    if (metI && !metJ && compIImpliesJ && isPartnerStateSubset(cj.partnerStates, ci.partnerStates))
                        return true;
                    if (metJ && !metI && compJImpliesI && isPartnerStateSubset(ci.partnerStates, cj.partnerStates))
                        return true;
                }
            }
        }
    }
    return false;
}

std::vector<ExpandedRuleInfo::ContextConstraint> buildConstraintsForCombo(
    std::uint64_t combo,
    const std::vector<ContextCondition> &conditions) {
    std::vector<ExpandedRuleInfo::ContextConstraint> constraints;
    constraints.reserve(conditions.size());
    for (std::size_t ci = 0; ci < conditions.size(); ++ci) {
        const bool conditionMet = ((combo >> ci) & std::uint64_t(1)) != 0;
        const auto &cond = conditions[ci];
        ExpandedRuleInfo::ContextConstraint cc;
        cc.reactantIdx = cond.reactantIdx;
        cc.compName = cond.compName;
        cc.mustBeBound = conditionMet;
        cc.isCenterSite = cond.isCenterSite;
        cc.kind = cond.kind;
        cc.stateValue = cond.stateValue;
        cc.partnerType = cond.partnerType;
        cc.partnerComp = cond.partnerComp;
        cc.partnerStates = cond.partnerStates;
        cc.partnerCompartment = cond.partnerCompartment;
        constraints.push_back(std::move(cc));
    }
    return constraints;
}

} // namespace

EnergyFunction::EnergyFunction(double phi, double RT) : phi(phi), RT(RT) {}
EnergyFunction::~EnergyFunction() {}

void EnergyFunction::addEnergyPattern(const EnergyPatternInfo &ep) {
    const int patternIndex = static_cast<int>(patterns.size());
    patterns.push_back(ep);

    std::set<BindingPatternKey> bindingKeys;
    for (const auto &bond : ep.bonds) {
        if (bond.mol1 < 0 || bond.mol2 < 0 || bond.comp1 < 0 || bond.comp2 < 0 ||
            static_cast<std::size_t>(bond.mol1) >= ep.molecules.size() ||
            static_cast<std::size_t>(bond.mol2) >= ep.molecules.size()) {
            continue;
        }
        const auto &m1 = ep.molecules[static_cast<std::size_t>(bond.mol1)];
        const auto &m2 = ep.molecules[static_cast<std::size_t>(bond.mol2)];
        if (static_cast<std::size_t>(bond.comp1) >= m1.components.size() ||
            static_cast<std::size_t>(bond.comp2) >= m2.components.size()) {
            continue;
        }
        std::pair<std::string, std::string> e1(
            m1.typeName, m1.components[static_cast<std::size_t>(bond.comp1)].name);
        std::pair<std::string, std::string> e2(
            m2.typeName, m2.components[static_cast<std::size_t>(bond.comp2)].name);
        if (e2 < e1) std::swap(e1, e2);
        bindingKeys.emplace(e1.first, e1.second, e2.first, e2.second);
    }
    for (const auto &key : bindingKeys)
        bindingPatternIndex[key].push_back(patternIndex);

    std::set<StatePatternKey> siteBondKeys;
    std::set<StatePatternKey> stateKeys;
    for (const auto &mol : ep.molecules) {
        for (const auto &comp : mol.components) {
            if (comp.isWildcardBound || comp.isUnbound) {
                siteBondKeys.emplace(mol.typeName, comp.name);
            }
            if (!comp.stateConstraint.empty()) {
                stateKeys.emplace(mol.typeName, comp.name);
            }
        }
    }
    for (const auto &key : siteBondKeys)
        siteBondPatternIndex[key].push_back(patternIndex);
    for (const auto &key : stateKeys)
        statePatternIndex[key].push_back(patternIndex);
}

void EnergyFunction::updateEnergiesFromSystem(const System *s) {
    if (s == nullptr) return;
    const auto &params = s->getParameterMap();
    for (auto &ep : patterns) {
        if (ep.energyEvaluator) {
            const double val = ep.energyEvaluator(params);
            if (!std::isfinite(val)) {
                cerr << "Error: energy pattern '" << ep.id
                     << "' evaluated to non-finite value after parameter update. Quitting."
                     << endl;
                exit(1);
            }
            ep.energyValue = val;
        }
    }
}

void EnergyFunction::findRelevantPatternsForBinding(
    const string &molType1, const string &site1,
    const string &molType2, const string &site2,
    vector<int> &relevant
) const {
    relevant.clear();
    std::set<int> seen;
    auto append = [&](const vector<int> &indices) {
        for (int idx : indices) {
            if (seen.insert(idx).second) relevant.push_back(idx);
        }
    };

    std::pair<std::string, std::string> e1(molType1, site1);
    std::pair<std::string, std::string> e2(molType2, site2);
    if (e2 < e1) std::swap(e1, e2);
    BindingPatternKey key(e1.first, e1.second, e2.first, e2.second);
    auto found = bindingPatternIndex.find(key);
    if (found != bindingPatternIndex.end()) append(found->second);

    auto foundSite1 = siteBondPatternIndex.find(StatePatternKey(molType1, site1));
    if (foundSite1 != siteBondPatternIndex.end()) append(foundSite1->second);

    auto foundSite2 = siteBondPatternIndex.find(StatePatternKey(molType2, site2));
    if (foundSite2 != siteBondPatternIndex.end()) append(foundSite2->second);
}

void EnergyFunction::findRelevantPatternsForStateChange(
    const string &molType, const string &comp,
    vector<int> &relevant
) const {
    relevant.clear();
    auto found = statePatternIndex.find(StatePatternKey(molType, comp));
    if (found != statePatternIndex.end()) {
        relevant = found->second;
    }
}

bool EnergyFunction::getBindingContext(
    const string &molType1, const string &bindSite1,
    const string &molType2, const string &bindSite2,
    EnergyBindingContext &context,
    const MoleculeType *mt1,
    const string &runtimeSite1,
    const MoleculeType *mt2,
    const string &runtimeSite2
) const {
    context.baseEnergy = 0.0;
    context.conditions.clear();
    context.conditionalTerms.clear();
    context.basePatternIndices.clear();

    if (molType1 == molType2) return false;
    // bngsim: expandBindingRule() refuses a pattern this cannot represent.
    try {
        requireEnergyPatternsConnectedForBinding(patterns);
    } catch (const std::runtime_error &) {
        return false;
    }

    vector<int> relevant;
    findRelevantPatternsForBinding(molType1, bindSite1, molType2, bindSite2, relevant);
    if (relevant.empty()) return false;

    vector<int> alwaysPatterns;
    vector<CenterEmbedding> conditionalEmbeddings;

    for (int pi : relevant) {
        const EnergyPatternInfo &ep = patterns[static_cast<std::size_t>(pi)];

        // Compact EnergyRxnClass only handles explicit-bond patterns without
        // unbound/wildcard/state/partner-state/compartment constraints or
        // multi-hop/cyclic topologies.
        if (!ep.speciesCompartment.empty()) return false;

        int explicitCenterBondIdx = -1;
        int centerBondCount = 0;
        for (int bi = 0; bi < static_cast<int>(ep.bonds.size()); ++bi) {
            const auto &bond = ep.bonds[static_cast<std::size_t>(bi)];
            if (bond.mol1 < 0 || bond.mol2 < 0 ||
                static_cast<std::size_t>(bond.mol1) >= ep.molecules.size() ||
                static_cast<std::size_t>(bond.mol2) >= ep.molecules.size()) continue;
            const auto &m1 = ep.molecules[static_cast<std::size_t>(bond.mol1)];
            const auto &m2 = ep.molecules[static_cast<std::size_t>(bond.mol2)];
            if (static_cast<std::size_t>(bond.comp1) >= m1.components.size() ||
                static_cast<std::size_t>(bond.comp2) >= m2.components.size()) continue;
            const auto &c1 = m1.components[static_cast<std::size_t>(bond.comp1)];
            const auto &c2 = m2.components[static_cast<std::size_t>(bond.comp2)];
            if ((m1.typeName == molType1 && c1.name == bindSite1 &&
                 m2.typeName == molType2 && c2.name == bindSite2) ||
                (m2.typeName == molType1 && c2.name == bindSite1 &&
                 m1.typeName == molType2 && c1.name == bindSite2)) {
                explicitCenterBondIdx = bi;
                ++centerBondCount;
            }
        }
        if (centerBondCount != 1) return false;

        const auto &centerBond = ep.bonds[static_cast<std::size_t>(explicitCenterBondIdx)];
        if (!isEnergyPattern1HopAcyclicForCenter(
                ep, {centerBond.mol1, centerBond.mol2}, explicitCenterBondIdx)) {
            return false;
        }

        int weightedMoleculeCount = 0;
        for (const auto &mol : ep.molecules) {
            if (!mol.compartment.empty()) return false;
            if (mol.typeName == molType1) ++weightedMoleculeCount;
            const bool isReactantType =
                (mol.typeName == molType1 || mol.typeName == molType2);
            if (!isReactantType) {
                for (const auto &comp : mol.components) {
                    if (!comp.stateConstraint.empty()) return false;
                }
                continue;
            }
            for (const auto &comp : mol.components) {
                if ((mol.typeName == molType1 && comp.name == bindSite1) ||
                    (mol.typeName == molType2 && comp.name == bindSite2)) {
                    if (!comp.stateConstraint.empty()) return false;
                    continue;
                }
                if (!comp.stateConstraint.empty() || comp.isUnbound || comp.isWildcardBound) {
                    return false;
                }
            }
        }
        if (weightedMoleculeCount != 1) return false;

        int r0Mol = centerBond.mol1, r0Comp = centerBond.comp1;
        int r1Mol = centerBond.mol2, r1Comp = centerBond.comp2;
        if (ep.molecules[static_cast<std::size_t>(r0Mol)].typeName != molType1) {
            std::swap(r0Mol, r1Mol);
            std::swap(r0Comp, r1Comp);
        }

        std::vector<std::vector<std::string> > r0Assigns, r1Assigns;
        enumerateConcreteMoleculeAssignments(
            ep.molecules[static_cast<std::size_t>(r0Mol)], r0Comp, mt1, runtimeSite1, r0Assigns);
        enumerateConcreteMoleculeAssignments(
            ep.molecules[static_cast<std::size_t>(r1Mol)], r1Comp, mt2, runtimeSite2, r1Assigns);
        if (r0Assigns.empty() || r1Assigns.empty()) return false;

        std::set<std::vector<ConditionKey> > seenEmbeds;
        for (const auto &a0 : r0Assigns) {
            for (const auto &a1 : r1Assigns) {
                CenterEmbedding emb;
                emb.patternIndex = pi;
                emb.sign = +1.0;
                extractMoleculeContextConditions(
                    ep, r0Mol, 0, r0Comp, r1Mol, false, a0, emb.rawConditions);
                extractMoleculeContextConditions(
                    ep, r1Mol, 1, r1Comp, r0Mol, false, a1, emb.rawConditions);
                std::vector<ConditionKey> sig;
                for (const auto &c : emb.rawConditions) sig.push_back(makeConditionKey(c));
                std::sort(sig.begin(), sig.end());
                sig.erase(std::unique(sig.begin(), sig.end()), sig.end());
                if (!seenEmbeds.insert(sig).second) continue;

                if (emb.rawConditions.empty()) {
                    alwaysPatterns.push_back(pi);
                } else {
                    for (const auto &c : emb.rawConditions) {
                        if (c.kind != ContextCondition::Kind::Bond ||
                            c.reactantIdx != 0 || !c.partnerStates.empty() ||
                            !c.partnerCompartment.empty()) {
                            return false;
                        }
                    }
                    conditionalEmbeddings.push_back(std::move(emb));
                }
            }
        }
    }

    for (int pi : alwaysPatterns) {
        context.baseEnergy += patterns[static_cast<std::size_t>(pi)].energyValue;
        context.basePatternIndices.push_back(pi);
    }
    if (conditionalEmbeddings.empty()) return false;

    map<ConditionKey, int> condIndexByKey;
    std::set<std::pair<int, std::string> > seenSite;
    for (auto &emb : conditionalEmbeddings) {
        emb.requiredMask = 0;
        for (const auto &cc : emb.rawConditions) {
            const ConditionKey key = makeConditionKey(cc);
            auto it = condIndexByKey.find(key);
            int idx = -1;
            if (it == condIndexByKey.end()) {
                // Reject competing different partners on the same concrete site
                if (!seenSite.emplace(cc.reactantIdx, cc.compName).second) {
                    return false;
                }
                idx = static_cast<int>(context.conditions.size());
                if (idx >= 64) return false;
                condIndexByKey.emplace(key, idx);
                ContextCondition stored = cc;
                stored.gatedPatternIndices.push_back(emb.patternIndex);
                context.conditions.push_back(std::move(stored));
            } else {
                idx = it->second;
                auto &gated = context.conditions[static_cast<std::size_t>(idx)].gatedPatternIndices;
                if (std::find(gated.begin(), gated.end(), emb.patternIndex) == gated.end()) {
                    gated.push_back(emb.patternIndex);
                }
            }
            emb.requiredMask |= (std::uint64_t(1) << idx);
        }
    }

    if (context.conditions.empty() || context.conditions.size() >= 64) return false;

    for (const auto &emb : conditionalEmbeddings) {
        if (emb.requiredMask == 0) return false;
        EnergyPatternTerm term;
        term.energyValue = patterns[static_cast<std::size_t>(emb.patternIndex)].energyValue;
        term.conditionMask = emb.requiredMask;
        term.sourcePatternIndex = emb.patternIndex;
        context.conditionalTerms.push_back(term);
    }

    return !context.conditionalTerms.empty();
}

/*
 * Expand a binding energy rule into conventional rules using exact per-embedding
 * condition extraction (including concrete repeated-site assignments) and
 * logical AND conjunction.
 */
vector<ExpandedRuleInfo> EnergyFunction::expandBindingRule(
    const string &rxnName,
    double Ea0,
    double phiVal,
    const string &molType1, const string &bindSite1,
    const string &molType2, const string &bindSite2,
    const MoleculeType *mt1,
    const string &runtimeSite1,
    const MoleculeType *mt2,
    const string &runtimeSite2
) const {
    vector<ExpandedRuleInfo> expanded;
    requireEnergyPatternsConnectedForBinding(patterns);

    vector<int> relevant;
    findRelevantPatternsForBinding(molType1, bindSite1, molType2, bindSite2, relevant);

    if (relevant.empty()) {
        cerr << "Warning: Arrhenius rule " << rxnName
             << " has no overlapping energy patterns. ΔG=0." << endl;

        ExpandedRuleInfo fwd;
        fwd.name = rxnName + "_fwd";
        fwd.deltaG = 0.0;
        fwd.rate = computeForwardRate(Ea0, 0.0, phiVal);
        fwd.isForward = true;
        expanded.push_back(fwd);

        ExpandedRuleInfo rev;
        rev.name = rxnName + "_rev";
        rev.deltaG = 0.0;
        rev.rate = computeReverseRate(Ea0, 0.0, phiVal);
        rev.isForward = false;
        expanded.push_back(rev);
        return expanded;
    }

    vector<CenterEmbedding> alwaysEmbeddings;
    vector<CenterEmbedding> conditionalEmbeddings;

    for (int pi : relevant) {
        const EnergyPatternInfo &ep = patterns[static_cast<std::size_t>(pi)];
        std::set<std::vector<ConditionKey> > seenBondEmbedKeys;
        bool matchedExplicitBond = false;

        // 1. Explicit bond embeddings matching (molType1.bindSite1 - molType2.bindSite2)
        for (int bi = 0; bi < static_cast<int>(ep.bonds.size()); ++bi) {
            const auto &bond = ep.bonds[static_cast<std::size_t>(bi)];
            if (bond.mol1 < 0 || bond.mol2 < 0 ||
                static_cast<std::size_t>(bond.mol1) >= ep.molecules.size() ||
                static_cast<std::size_t>(bond.mol2) >= ep.molecules.size()) continue;
            const auto &m1 = ep.molecules[static_cast<std::size_t>(bond.mol1)];
            const auto &m2 = ep.molecules[static_cast<std::size_t>(bond.mol2)];
            if (static_cast<std::size_t>(bond.comp1) >= m1.components.size() ||
                static_cast<std::size_t>(bond.comp2) >= m2.components.size()) continue;
            const auto &c1 = m1.components[static_cast<std::size_t>(bond.comp1)];
            const auto &c2 = m2.components[static_cast<std::size_t>(bond.comp2)];

            auto tryOrientation = [&](int r0Mol, int r0Comp, int r1Mol, int r1Comp) {
                requireEnergyPattern1HopAcyclicForCenter(ep, {r0Mol, r1Mol}, bi);
                matchedExplicitBond = true;

                std::vector<std::vector<std::string> > r0Assigns, r1Assigns;
                enumerateConcreteMoleculeAssignments(
                    ep.molecules[static_cast<std::size_t>(r0Mol)], r0Comp, mt1, runtimeSite1, r0Assigns);
                enumerateConcreteMoleculeAssignments(
                    ep.molecules[static_cast<std::size_t>(r1Mol)], r1Comp, mt2, runtimeSite2, r1Assigns);

                for (const auto &a0 : r0Assigns) {
                    for (const auto &a1 : r1Assigns) {
                        CenterEmbedding emb;
                        emb.patternIndex = pi;
                        emb.sign = +1.0;
                        extractMoleculeContextConditions(
                            ep, r0Mol, 0, r0Comp, r1Mol, false, a0, emb.rawConditions);
                        extractMoleculeContextConditions(
                            ep, r1Mol, 1, r1Comp, r0Mol, false, a1, emb.rawConditions);

                        std::vector<ConditionKey> sig;
                        for (const auto &c : emb.rawConditions) sig.push_back(makeConditionKey(c));
                        std::sort(sig.begin(), sig.end());
                        sig.erase(std::unique(sig.begin(), sig.end()), sig.end());
                        if (!seenBondEmbedKeys.insert(sig).second) continue;

                        if (emb.rawConditions.empty()) alwaysEmbeddings.push_back(std::move(emb));
                        else conditionalEmbeddings.push_back(std::move(emb));
                    }
                }
            };

            if (m1.typeName == molType1 && c1.name == bindSite1 &&
                m2.typeName == molType2 && c2.name == bindSite2) {
                tryOrientation(bond.mol1, bond.comp1, bond.mol2, bond.comp2);
            }
            if (m2.typeName == molType1 && c2.name == bindSite1 &&
                m1.typeName == molType2 && c1.name == bindSite2) {
                tryOrientation(bond.mol2, bond.comp2, bond.mol1, bond.comp1);
            }
        }

        // bngsim: a pattern that also writes the binding site free or !+
        // (B(a!1,a), L(r!1,r!+)) matches the binding through that copy of
        // the site as well, but the embeddings below are tried only when no
        // explicit bond matched, so its change in count was left out of ΔG
        // with no error.
        if (matchedExplicitBond) {
            for (const auto &mol : ep.molecules) {
                for (const auto &comp : mol.components) {
                    const bool isBindSite =
                        (mol.typeName == molType1 && comp.name == bindSite1) ||
                        (mol.typeName == molType2 && comp.name == bindSite2);
                    if (isBindSite && (comp.isUnbound || comp.isWildcardBound)) {
                        throw std::runtime_error(
                            "Energy rule expansion cannot represent energy pattern '" +
                            ep.id + "' for Arrhenius rule '" + rxnName + "' (it writes " +
                            mol.typeName + "." + comp.name + " both with the rule's bond and " +
                            (comp.isUnbound ? "free" : "bound to anything") +
                            "; the expansion counts only the first)");
                    }
                }
            }
        }

        // 2. Wildcard-bond (!+) and explicitly unbound (A(b)) single-site embeddings
        if (!matchedExplicitBond) {
            auto trySiteReactant = [&](int reactantIdx, const string &mtName,
                                       const string &siteName, const MoleculeType *mt,
                                       const string &rtSite) {
                std::set<std::vector<ConditionKey> > seenSiteEmbedKeys;
                for (int mi = 0; mi < static_cast<int>(ep.molecules.size()); ++mi) {
                    const auto &mol = ep.molecules[static_cast<std::size_t>(mi)];
                    if (mol.typeName != mtName) continue;
                    for (int ci = 0; ci < static_cast<int>(mol.components.size()); ++ci) {
                        const auto &comp = mol.components[static_cast<std::size_t>(ci)];
                        if (comp.name != siteName) continue;
                        if (!comp.isWildcardBound && !comp.isUnbound) continue;

                        requireEnergyPattern1HopAcyclicForCenter(ep, {mi}, -1);
                        std::vector<std::vector<std::string> > assigns;
                        enumerateConcreteMoleculeAssignments(mol, ci, mt, rtSite, assigns);
                        for (const auto &a : assigns) {
                            CenterEmbedding emb;
                            emb.patternIndex = pi;
                            // Binding creates a bond: !+ is GAINED (+1), unbound is LOST (-1).
                            emb.sign = comp.isWildcardBound ? +1.0 : -1.0;
                            extractMoleculeContextConditions(
                                ep, mi, reactantIdx, ci, -1, false, a, emb.rawConditions);

                            std::vector<ConditionKey> sig;
                            for (const auto &c : emb.rawConditions) sig.push_back(makeConditionKey(c));
                            std::sort(sig.begin(), sig.end());
                            sig.erase(std::unique(sig.begin(), sig.end()), sig.end());
                            if (!seenSiteEmbedKeys.insert(sig).second) continue;

                            if (emb.rawConditions.empty()) alwaysEmbeddings.push_back(std::move(emb));
                            else conditionalEmbeddings.push_back(std::move(emb));
                        }
                    }
                }
            };
            trySiteReactant(0, molType1, bindSite1, mt1, runtimeSite1);
            trySiteReactant(1, molType2, bindSite2, mt2, runtimeSite2);
        }
    }

    double baseG = 0.0;
    std::vector<std::pair<int, double> > baseContribs;
    for (const auto &emb : alwaysEmbeddings) {
        baseG += emb.sign * patterns[static_cast<std::size_t>(emb.patternIndex)].energyValue;
        baseContribs.emplace_back(emb.patternIndex, emb.sign);
    }

    map<ConditionKey, int> condIndexByKey;
    vector<ContextCondition> conditions;
    for (auto &emb : conditionalEmbeddings) {
        emb.requiredMask = 0;
        for (const auto &cc : emb.rawConditions) {
            const ConditionKey key = makeConditionKey(cc);
            auto it = condIndexByKey.find(key);
            int idx = -1;
            if (it == condIndexByKey.end()) {
                idx = static_cast<int>(conditions.size());
                if (idx >= 63) {
                    throw std::runtime_error(
                        "Arrhenius rule '" + rxnName +
                        "' requires too many context conditions for materialized expansion.");
                }
                condIndexByKey.emplace(key, idx);
                ContextCondition stored = cc;
                stored.gatedPatternIndices.push_back(emb.patternIndex);
                conditions.push_back(std::move(stored));
            } else {
                idx = it->second;
                conditions[static_cast<std::size_t>(idx)].gatedPatternIndices.push_back(emb.patternIndex);
            }
            emb.requiredMask |= (std::uint64_t(1) << idx);
        }
    }

    // bngsim: when both ends of the bond are one site of one molecule type
    // (A(a) + A(a)), a context condition on one end has a mirror on the
    // other.  A pair that meets it on one end only matches both mirrored
    // variants, one orientation each, and bound and unbound at twice the
    // rate with no error.
    if (molType1 == molType2 && bindSite1 == bindSite2 && !conditions.empty()) {
        throw std::runtime_error(
            "Arrhenius rule '" + rxnName + "' joins or separates two molecules of type " +
            molType1 + " at site " + bindSite1 + ", and its energy patterns give "
            "the binding a context; the expansion would count a pair that meets "
            "the context on one end twice");
    }

    if (conditions.empty()) {
        ExpandedRuleInfo fwd;
        fwd.name = rxnName + "_fwd";
        fwd.deltaG = baseG;
        fwd.rate = computeForwardRate(Ea0, baseG, phiVal);
        fwd.isForward = true;
        fwd.activePatternContributions = baseContribs;
        expanded.push_back(fwd);

        ExpandedRuleInfo rev;
        rev.name = rxnName + "_rev";
        rev.deltaG = baseG;
        rev.rate = computeReverseRate(Ea0, baseG, phiVal);
        rev.isForward = false;
        rev.activePatternContributions = baseContribs;
        expanded.push_back(rev);

        cout << "  Expanded " << rxnName << " → 1 forward + 1 reverse rule"
             << "  (ΔG=" << baseG << ", k_fwd=" << fwd.rate
             << ", k_rev=" << rev.rate << ")" << endl;
        return expanded;
    }

    const int nCond = static_cast<int>(conditions.size());
    const std::uint64_t nCombinations = std::uint64_t(1) << nCond;

    cout << "  Expanding " << rxnName << " with " << nCond
         << " context condition(s), up to " << nCombinations
         << " variant(s) per direction:" << endl;

    for (std::uint64_t combo = 0; combo < nCombinations; ++combo) {
        if (isComboContradictory(combo, conditions)) continue;

        double deltaG = baseG;
        std::vector<std::pair<int, double> > activeContribs = baseContribs;
        for (const auto &emb : conditionalEmbeddings) {
            if ((combo & emb.requiredMask) == emb.requiredMask) {
                deltaG += emb.sign * patterns[static_cast<std::size_t>(emb.patternIndex)].energyValue;
                activeContribs.emplace_back(emb.patternIndex, emb.sign);
            }
        }

        const auto constraints = buildConstraintsForCombo(combo, conditions);

        {
            ExpandedRuleInfo rule;
            stringstream ss;
            ss << rxnName << "_fwd_v" << combo;
            rule.name = ss.str();
            rule.deltaG = deltaG;
            rule.rate = computeForwardRate(Ea0, deltaG, phiVal);
            rule.isForward = true;
            rule.constraints = constraints;
            rule.activePatternContributions = activeContribs;
            expanded.push_back(std::move(rule));
        }

        {
            ExpandedRuleInfo rule;
            stringstream ss;
            ss << rxnName << "_rev_v" << combo;
            rule.name = ss.str();
            rule.deltaG = deltaG;
            rule.rate = computeReverseRate(Ea0, deltaG, phiVal);
            rule.isForward = false;
            rule.constraints = constraints;
            rule.activePatternContributions = activeContribs;
            expanded.push_back(std::move(rule));
        }
    }

    return expanded;
}

/*
 * Expand a state-change energy rule using exact per-embedding condition
 * extraction and logical AND conjunction.
 */
vector<ExpandedRuleInfo> EnergyFunction::expandStateChangeRule(
    const string &rxnName,
    double Ea0,
    double phiVal,
    const string &molType, const string &comp,
    const string &stateFrom, const string &stateTo,
    const MoleculeType *mt,
    const string &runtimeComp
) const {
    vector<ExpandedRuleInfo> expanded;

    vector<int> relevant;
    findRelevantPatternsForStateChange(molType, comp, relevant);

    vector<CenterEmbedding> alwaysEmbeddings;
    vector<CenterEmbedding> conditionalEmbeddings;

    for (int pi : relevant) {
        const EnergyPatternInfo &ep = patterns[static_cast<std::size_t>(pi)];
        std::set<std::pair<int, std::vector<ConditionKey> > > seenEmbedKeys;

        for (int mi = 0; mi < static_cast<int>(ep.molecules.size()); ++mi) {
            const auto &mol = ep.molecules[static_cast<std::size_t>(mi)];
            if (mol.typeName != molType) continue;
            for (int ci = 0; ci < static_cast<int>(mol.components.size()); ++ci) {
                const auto &c = mol.components[static_cast<std::size_t>(ci)];
                if (c.name != comp || c.stateConstraint.empty()) continue;

                double sign = 0.0;
                if (c.stateConstraint == stateTo) sign = +1.0;
                else if (c.stateConstraint == stateFrom) sign = -1.0;
                else continue;

                requireEnergyPattern1HopAcyclicForCenter(ep, {mi}, -1);
                std::vector<std::vector<std::string> > assigns;
                enumerateConcreteMoleculeAssignments(mol, ci, mt, runtimeComp, assigns);

                for (const auto &a : assigns) {
                    CenterEmbedding emb;
                    emb.patternIndex = pi;
                    emb.sign = sign;
                    extractMoleculeContextConditions(
                        ep, mi, 0, ci, -1, true, a, emb.rawConditions);

                    std::vector<ConditionKey> sig;
                    for (const auto &cond : emb.rawConditions) sig.push_back(makeConditionKey(cond));
                    std::sort(sig.begin(), sig.end());
                    sig.erase(std::unique(sig.begin(), sig.end()), sig.end());
                    const int signTag = (sign > 0.0) ? 1 : -1;
                    if (!seenEmbedKeys.emplace(signTag, sig).second) continue;

                    if (emb.rawConditions.empty()) alwaysEmbeddings.push_back(std::move(emb));
                    else conditionalEmbeddings.push_back(std::move(emb));
                }
            }
        }
    }

    double baseG = 0.0;
    std::vector<std::pair<int, double> > baseContribs;
    for (const auto &emb : alwaysEmbeddings) {
        baseG += emb.sign * patterns[static_cast<std::size_t>(emb.patternIndex)].energyValue;
        baseContribs.emplace_back(emb.patternIndex, emb.sign);
    }

    map<ConditionKey, int> condIndexByKey;
    vector<ContextCondition> conditions;
    for (auto &emb : conditionalEmbeddings) {
        emb.requiredMask = 0;
        for (const auto &cc : emb.rawConditions) {
            const ConditionKey key = makeConditionKey(cc);
            auto it = condIndexByKey.find(key);
            int idx = -1;
            if (it == condIndexByKey.end()) {
                idx = static_cast<int>(conditions.size());
                if (idx >= 63) {
                    throw std::runtime_error(
                        "Arrhenius state-change rule '" + rxnName +
                        "' requires too many context conditions for materialized expansion.");
                }
                condIndexByKey.emplace(key, idx);
                ContextCondition stored = cc;
                stored.gatedPatternIndices.push_back(emb.patternIndex);
                conditions.push_back(std::move(stored));
            } else {
                idx = it->second;
                conditions[static_cast<std::size_t>(idx)].gatedPatternIndices.push_back(emb.patternIndex);
            }
            emb.requiredMask |= (std::uint64_t(1) << idx);
        }
    }

    if (conditions.empty()) {
        ExpandedRuleInfo fwd;
        fwd.name = rxnName + "_fwd";
        fwd.deltaG = baseG;
        fwd.rate = computeForwardRate(Ea0, baseG, phiVal);
        fwd.isForward = true;
        fwd.activePatternContributions = baseContribs;
        expanded.push_back(fwd);

        ExpandedRuleInfo rev;
        rev.name = rxnName + "_rev";
        rev.deltaG = baseG;
        rev.rate = computeReverseRate(Ea0, baseG, phiVal);
        rev.isForward = false;
        rev.activePatternContributions = baseContribs;
        expanded.push_back(rev);

        cout << "  Expanded state-change " << rxnName << " → 1 forward + 1 reverse rule"
             << "  (ΔG=" << baseG << ", k_fwd=" << fwd.rate
             << ", k_rev=" << rev.rate << ")" << endl;
        return expanded;
    }

    const int nCond = static_cast<int>(conditions.size());
    const std::uint64_t nCombinations = std::uint64_t(1) << nCond;

    cout << "  Expanding state-change " << rxnName << " with " << nCond
         << " context condition(s), up to " << nCombinations
         << " variant(s) per direction:" << endl;

    for (std::uint64_t combo = 0; combo < nCombinations; ++combo) {
        if (isComboContradictory(combo, conditions)) continue;

        double deltaG = baseG;
        std::vector<std::pair<int, double> > activeContribs = baseContribs;
        for (const auto &emb : conditionalEmbeddings) {
            if ((combo & emb.requiredMask) == emb.requiredMask) {
                deltaG += emb.sign * patterns[static_cast<std::size_t>(emb.patternIndex)].energyValue;
                activeContribs.emplace_back(emb.patternIndex, emb.sign);
            }
        }

        const auto constraints = buildConstraintsForCombo(combo, conditions);

        {
            ExpandedRuleInfo rule;
            stringstream ss;
            ss << rxnName << "_fwd_v" << combo;
            rule.name = ss.str();
            rule.deltaG = deltaG;
            rule.rate = computeForwardRate(Ea0, deltaG, phiVal);
            rule.isForward = true;
            rule.constraints = constraints;
            rule.activePatternContributions = activeContribs;
            expanded.push_back(std::move(rule));
        }

        {
            ExpandedRuleInfo rule;
            stringstream ss;
            ss << rxnName << "_rev_v" << combo;
            rule.name = ss.str();
            rule.deltaG = deltaG;
            rule.rate = computeReverseRate(Ea0, deltaG, phiVal);
            rule.isForward = false;
            rule.constraints = constraints;
            rule.activePatternContributions = activeContribs;
            expanded.push_back(std::move(rule));
        }
    }

    return expanded;
}
