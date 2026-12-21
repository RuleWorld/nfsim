/*
 * NFinput_energy.cpp
 *
 * Integration between the energy rule expansion engine and NFsim's
 * XML input pipeline. Contains:
 *   - parseEnergyPatterns(): reads <ListOfEnergyPatterns> from XML
 *   - createExpandedBindingReactions(): builds compact mapping-local or
 *     materialized reaction classes from energy rules
 *   - createExpandedStateChangeReactions(): builds materialized reaction
 *     classes from state-change energy rules
 *
 * These are called from NFinput.cpp at the appropriate points in
 * the parsing pipeline.
 */

#include "../NFcore/NFcore.hh"
#include "../NFcore/compartment.hh"
#include "../NFcore/energyPattern.hh"
#include "../NFfunction/NFfunction.hh"
#include "../NFreactions/reactions/reaction.hh"
#include "NFinput.hh"
#include "NFinput_energy.hh"
#include "TinyXML/tinyxml.h"

#include <algorithm>
#include <map>
#include <set>
#include <string>
#include <vector>
#include <iostream>
#include <cmath>
#include <stdexcept>

using namespace std;
using namespace NFcore;


namespace NFinput {

double evaluateEnergyExpression(const string &expression,
                                map<string, double> &parameters)
{
    mu::Parser parser;
    for (auto &parameter : parameters)
        parser.DefineVar(parameter.first, &parameter.second);
    double value;
    try {
        parser.SetExpr(expression);
        value = parser.Eval();
    } catch (const mu::Parser::exception_type &error) {
        throw std::runtime_error(error.GetMsg());
    }
    if (!std::isfinite(value))
        throw std::runtime_error("energy expression is not finite");
    return value;
}

namespace {

bool isPartnerStateSubset(
    const vector<pair<string, string> > &sub,
    const vector<pair<string, string> > &sup)
{
    for (const auto &kv : sub) {
        if (std::find(sup.begin(), sup.end(), kv) == sup.end()) return false;
    }
    return true;
}

// Check whether an expanded variant's constraints are compatible with all
// rule-level site constraints and compartments.
bool variantCompatibleWithRuleContext(
    const ExpandedRuleInfo &rule,
    const ArrheniusRuleContext &ruleContext)
{
    for (const auto &cc : rule.constraints) {
        if (cc.kind == ContextCondition::Kind::Compartment) {
            if (cc.reactantIdx >= 0 && cc.reactantIdx < 2) {
                Compartment *ruleComp = ruleContext.reactantCompartments[cc.reactantIdx];
                if (ruleComp != nullptr) {
                    const bool same = (ruleComp->getId() == cc.stateValue);
                    if (cc.mustBeBound && !same) return false;
                    if (!cc.mustBeBound && same) return false;
                }
            }
        }
    }

    for (const auto &rc : ruleContext.siteConstraints) {
        for (const auto &cc : rule.constraints) {
            if (cc.kind == ContextCondition::Kind::Compartment) continue;
            if (cc.reactantIdx != rc.reactantIdx) continue;
            if (cc.compName != rc.compName) continue;

            if (!rc.stateName.empty() && cc.kind == ContextCondition::Kind::State) {
                if (cc.mustBeBound && cc.stateValue != rc.stateName) return false;
                if (!cc.mustBeBound && cc.stateValue == rc.stateName) return false;
            }
            if (rc.requireEmpty) {
                if (cc.kind == ContextCondition::Kind::Bond && cc.mustBeBound) return false;
                if (cc.kind == ContextCondition::Kind::Unbound && !cc.mustBeBound) return false;
            }
            if (rc.requireBound) {
                if (cc.kind == ContextCondition::Kind::Bond && !cc.mustBeBound && cc.partnerType.empty())
                    return false;
                if (cc.kind == ContextCondition::Kind::Unbound && cc.mustBeBound) return false;
            }
            if (!rc.partnerType.empty()) {
                if (cc.kind == ContextCondition::Kind::Unbound && cc.mustBeBound) return false;
                if (cc.kind == ContextCondition::Kind::Bond) {
                    if (cc.partnerType.empty()) {
                        // Wildcard !+
                        if (!cc.mustBeBound) return false;
                    } else if (cc.mustBeBound) {
                        if (cc.partnerType != rc.partnerType || cc.partnerComp != rc.partnerComp)
                            return false;
                        if (!cc.partnerCompartment.empty() && !rc.partnerCompartment.empty() &&
                            cc.partnerCompartment != rc.partnerCompartment)
                            return false;
                        for (const auto &psR : rc.partnerStates) {
                            for (const auto &psC : cc.partnerStates) {
                                if (psR.first == psC.first && psR.second != psC.second)
                                    return false;
                            }
                        }
                    } else {
                        // Bond exclusion: contradicts rule bond if rule partner already guarantees
                        // everything the exclusion forbids.
                        if (cc.partnerType == rc.partnerType && cc.partnerComp == rc.partnerComp) {
                            const bool compGuaranteed = cc.partnerCompartment.empty() ||
                                cc.partnerCompartment == rc.partnerCompartment;
                            if (compGuaranteed && isPartnerStateSubset(cc.partnerStates, rc.partnerStates)) {
                                return false;
                            }
                        }
                    }
                }
            }
        }
    }
    return true;
}

// Helper: bind a concrete site on `target` to `partnerTM` on `partnerComp`,
// registering a symmetric component constraint on `partnerTM` first when
// `partnerComp` is an equivalence-class name on `partnerMT`.
void bindConcreteSiteToPartner(
    TemplateMolecule *target,
    const string &compName,
    TemplateMolecule *partnerTM,
    const string &partnerComp,
    int &symUidCounter)
{
    MoleculeType *partnerMT = partnerTM->getMoleculeType();
    if (partnerMT->isEquivalentComponent(partnerComp)) {
        string symUid = "ep_partner_" + NFutil::toString(symUidCounter++);
        partnerTM->addSymCompConstraint(
            partnerComp, symUid, TemplateMolecule::OCCUPIED, TemplateMolecule::NO_CONSTRAINT);
        TemplateMolecule::bind(target, compName, "", partnerTM, partnerComp, symUid);
    } else {
        TemplateMolecule::bind(target, compName, "", partnerTM, partnerComp, "");
    }
}

// Apply energy-pattern context constraints AND rule-level site constraints to
// reactant template(s) t0 (and optional t1 for binding).
bool applyConstraintsToTemplates(
    const ExpandedRuleInfo &rule,
    const ArrheniusRuleContext &ruleContext,
    TemplateMolecule *t0,
    TemplateMolecule *t1,
    System *s)
{
    auto targetFor = [&](int rIdx) -> TemplateMolecule* {
        return (rIdx == 0) ? t0 : t1;
    };

    set<pair<int, string> > appliedEmpty;
    set<pair<int, string> > appliedBound;
    set<pair<int, string> > appliedExactState;
    map<pair<int, string>, TemplateMolecule*> boundPartners;
    map<pair<int, string>, set<pair<string, string> > > boundPartnerAppliedStates;
    int symUidCounter = 0;

    for (const auto &cc : rule.constraints) {
        TemplateMolecule *target = targetFor(cc.reactantIdx);
        if (target == nullptr) return false;
        if (cc.kind == ContextCondition::Kind::Compartment) {
            Compartment *comp = s->getCompartment(cc.stateValue);
            if (comp == nullptr) return false;
            if (cc.mustBeBound) {
                if (target->getCompartment() != nullptr && target->getCompartment() != comp) {
                    return false;
                }
                target->setCompartment(comp);
            } else {
                // Negated compartment constraint is not supported on TemplateMolecule.
                cerr << "Error: Arrhenius rule '" << rule.name
                     << "' requires negated compartment constraint on '" << cc.stateValue
                     << "', which is unsupported." << endl;
                return false;
            }
            continue;
        }

        const string &compName = cc.compName;
        if (target->getMoleculeType()->isEquivalentComponent(compName)) return false;
        const auto siteKey = make_pair(cc.reactantIdx, compName);

        if (cc.kind == ContextCondition::Kind::State) {
            if (cc.mustBeBound) {
                if (appliedExactState.insert(siteKey).second) {
                    target->addComponentConstraint(compName, cc.stateValue);
                }
            } else {
                target->addComponentExclusion(compName, cc.stateValue);
            }
        } else if (cc.kind == ContextCondition::Kind::Unbound) {
            if (cc.mustBeBound) {
                if (appliedEmpty.insert(siteKey).second) {
                    target->addEmptyComponent(compName);
                }
            } else {
                if (boundPartners.count(siteKey) == 0 && appliedBound.insert(siteKey).second) {
                    target->addBoundComponent(compName);
                }
            }
        } else {
            // Kind::Bond
            if (cc.mustBeBound) {
                if (cc.partnerType.empty()) {
                    if (boundPartners.count(siteKey) == 0 && appliedBound.insert(siteKey).second) {
                        target->addBoundComponent(compName);
                    }
                } else {
                    MoleculeType *partnerMT = s->getMoleculeTypeByName(cc.partnerType);
                    if (partnerMT == nullptr) return false;
                    TemplateMolecule *partnerTM = nullptr;
                    auto pIt = boundPartners.find(siteKey);
                    if (pIt == boundPartners.end()) {
                        partnerTM = new TemplateMolecule(partnerMT);
                        boundPartners.emplace(siteKey, partnerTM);
                        bindConcreteSiteToPartner(target, compName, partnerTM, cc.partnerComp, symUidCounter);
                    } else {
                        partnerTM = pIt->second;
                    }
                    if (!cc.partnerCompartment.empty()) {
                        Compartment *partnerComp = s->getCompartment(cc.partnerCompartment);
                        if (partnerComp == nullptr) return false;
                        if (partnerTM->getCompartment() != nullptr &&
                            partnerTM->getCompartment() != partnerComp) {
                            return false;
                        }
                        partnerTM->setCompartment(partnerComp);
                    }
                    auto &pStates = boundPartnerAppliedStates[siteKey];
                    for (const auto &ps : cc.partnerStates) {
                        if (partnerMT->isEquivalentComponent(ps.first)) {
                            return false;
                        }
                        if (pStates.insert(ps).second) {
                            partnerTM->addComponentConstraint(ps.first, ps.second);
                        }
                    }
                }
            } else {
                if (cc.partnerType.empty()) {
                    if (appliedEmpty.insert(siteKey).second) {
                        target->addEmptyComponent(compName);
                    }
                } else {
                    MoleculeType *partnerMT = s->getMoleculeTypeByName(cc.partnerType);
                    if (partnerMT == nullptr) return false;
                    for (const auto &ps : cc.partnerStates) {
                        if (partnerMT->isEquivalentComponent(ps.first)) {
                            return false;
                        }
                    }
                    Compartment *partnerComp = cc.partnerCompartment.empty()
                        ? nullptr : s->getCompartment(cc.partnerCompartment);
                    if (!cc.partnerCompartment.empty() && partnerComp == nullptr) return false;
                    target->addBondExclusion(
                        compName, partnerMT, cc.partnerComp, cc.partnerStates, partnerComp);
                }
            }
        }
    }

    // Apply rule-level site constraints, avoiding duplicates with already-applied constraints.
    for (const auto &rc : ruleContext.siteConstraints) {
        TemplateMolecule *target = targetFor(rc.reactantIdx);
        if (target == nullptr) return false;
        if (target->getMoleculeType()->isEquivalentComponent(rc.compName)) return false;
        if (rc.requireEmpty && (rc.requireBound || !rc.partnerType.empty())) return false;
        const auto siteKey = make_pair(rc.reactantIdx, rc.compName);

        if (!rc.stateName.empty() && appliedExactState.insert(siteKey).second) {
            target->addComponentConstraint(rc.compName, rc.stateName);
        }
        if (rc.requireEmpty && appliedEmpty.insert(siteKey).second) {
            target->addEmptyComponent(rc.compName);
        }
        if (!rc.partnerType.empty()) {
            MoleculeType *partnerMT = s->getMoleculeTypeByName(rc.partnerType);
            if (partnerMT == nullptr) return false;
            TemplateMolecule *partnerTM = nullptr;
            auto pIt = boundPartners.find(siteKey);
            if (pIt == boundPartners.end()) {
                partnerTM = new TemplateMolecule(partnerMT);
                boundPartners.emplace(siteKey, partnerTM);
                bindConcreteSiteToPartner(target, rc.compName, partnerTM, rc.partnerComp, symUidCounter);
            } else {
                partnerTM = pIt->second;
            }
            if (!rc.partnerCompartment.empty()) {
                Compartment *partnerComp = s->getCompartment(rc.partnerCompartment);
                if (partnerComp == nullptr) return false;
                if (partnerTM->getCompartment() != nullptr &&
                    partnerTM->getCompartment() != partnerComp) {
                    return false;
                }
                partnerTM->setCompartment(partnerComp);
            }
            auto &pStates = boundPartnerAppliedStates[siteKey];
            for (const auto &ps : rc.partnerStates) {
                if (partnerMT->isEquivalentComponent(ps.first)) {
                    return false;
                }
                if (pStates.insert(ps).second) {
                    partnerTM->addComponentConstraint(ps.first, ps.second);
                }
            }
        } else if (rc.requireBound && boundPartners.count(siteKey) == 0 &&
                   appliedBound.insert(siteKey).second) {
            target->addBoundComponent(rc.compName);
        }
    }

    return true;
}

void attachLiveArrheniusRateExpression(
    BasicRxnClass *reaction,
    System *s,
    bool isForward,
    double staticPhi,
    double staticEa0,
    double rt,
    const vector<pair<int, double> > &contribs,
    const ArrheniusRuleContext &ruleContext)
{
    if (!ruleContext.phiExpr && !ruleContext.ea0Expr && contribs.empty()) {
        return;
    }
    auto phiFn = ruleContext.phiExpr;
    auto ea0Fn = ruleContext.ea0Expr;
    reaction->setBaseRateExpression(
        [s, isForward, staticPhi, staticEa0, rt, contribs, phiFn, ea0Fn]() -> double {
            const double curPhi = phiFn ? phiFn() : staticPhi;
            const double curEa0 = ea0Fn ? ea0Fn() : staticEa0;
            double curDeltaG = 0.0;
            EnergyFunction *curEf = s->getEnergyFunction();
            if (curEf != nullptr) {
                for (const auto &entry : contribs) {
                    if (entry.first >= 0 && entry.first < curEf->getNumPatterns()) {
                        curDeltaG += entry.second * curEf->getPattern(entry.first).energyValue;
                    }
                }
            }
            const double coeff = isForward ? curPhi : (curPhi - 1.0);
            return std::exp(-(curEa0 + coeff * curDeltaG) / rt);
        });
}

void parseEnergyMolecules(
    TiXmlElement *pListOfMols,
    EnergyPatternInfo &epInfo,
    map<string, pair<int, int> > &compIdMap)
{
    TiXmlElement *pMol;
    for (pMol = pListOfMols->FirstChildElement("Molecule");
         pMol != 0; pMol = pMol->NextSiblingElement("Molecule"))
    {
        EpMolecule mol;
        mol.xmlId = pMol->Attribute("id") ? pMol->Attribute("id") : "";
        mol.typeName = pMol->Attribute("name") ? pMol->Attribute("name") : "";
        mol.compartment = pMol->Attribute("compartment") ? pMol->Attribute("compartment") : "";
        int molIdx = (int)epInfo.molecules.size();

        TiXmlElement *pListOfComps = pMol->FirstChildElement("ListOfComponents");
        if (pListOfComps) {
            TiXmlElement *pComp;
            for (pComp = pListOfComps->FirstChildElement("Component");
                 pComp != 0; pComp = pComp->NextSiblingElement("Component"))
            {
                EpMolecule::CompInfo ci;
                ci.name = pComp->Attribute("name") ? pComp->Attribute("name") : "";
                string compId = pComp->Attribute("id") ? pComp->Attribute("id") : "";
                string numBonds = pComp->Attribute("numberOfBonds") ? pComp->Attribute("numberOfBonds") : "0";
                ci.isWildcardBound = (numBonds == "+");
                ci.isUnbound = (numBonds == "0");
                ci.isBound = (numBonds != "0" && numBonds != "" && numBonds != "?");
                ci.bondPartnerId = "";

                if (pComp->Attribute("state")) ci.stateConstraint = pComp->Attribute("state");

                int compIdx = (int)mol.components.size();
                compIdMap[compId] = make_pair(molIdx, compIdx);
                mol.components.push_back(ci);
            }
        }
        epInfo.molecules.push_back(mol);
    }
}

void parseEnergyBonds(
    TiXmlElement *pListOfBonds,
    EnergyPatternInfo &epInfo,
    map<string, pair<int, int> > &compIdMap)
{
    if (!pListOfBonds) return;
    TiXmlElement *pBond;
    for (pBond = pListOfBonds->FirstChildElement("Bond");
         pBond != 0; pBond = pBond->NextSiblingElement("Bond"))
    {
        string site1 = pBond->Attribute("site1") ? pBond->Attribute("site1") : "";
        string site2 = pBond->Attribute("site2") ? pBond->Attribute("site2") : "";
        if (compIdMap.count(site1) && compIdMap.count(site2)) {
            EnergyPatternInfo::Bond bond;
            bond.mol1 = compIdMap[site1].first; bond.comp1 = compIdMap[site1].second;
            bond.mol2 = compIdMap[site2].first; bond.comp2 = compIdMap[site2].second;
            epInfo.bonds.push_back(bond);
            epInfo.molecules[bond.mol1].components[bond.comp1].bondPartnerId = epInfo.molecules[bond.mol2].xmlId;
            epInfo.molecules[bond.mol2].components[bond.comp2].bondPartnerId = epInfo.molecules[bond.mol1].xmlId;
            epInfo.molecules[bond.mol1].components[bond.comp1].isBound = true;
            epInfo.molecules[bond.mol2].components[bond.comp2].isBound = true;
            epInfo.molecules[bond.mol1].components[bond.comp1].isWildcardBound = false;
            epInfo.molecules[bond.mol2].components[bond.comp2].isWildcardBound = false;
            epInfo.molecules[bond.mol1].components[bond.comp1].isUnbound = false;
            epInfo.molecules[bond.mol2].components[bond.comp2].isUnbound = false;
        }
    }
}

} // namespace

static void collectSitesThatCanBind(
    TiXmlElement *el,
    const string &molName,
    map<string, pair<string, string> > &siteById,
    set<string> &bondSiteIds,
    set<pair<string, string> > &canBind)
{
    for (TiXmlElement *c = el->FirstChildElement(); c != 0; c = c->NextSiblingElement()) {
        const string tag = c->Value() ? c->Value() : "";
        string childMol = molName;
        if (tag == "Molecule") childMol = c->Attribute("name") ? c->Attribute("name") : "";
        if (tag == "Component" && !molName.empty() && c->Attribute("name")) {
            const pair<string, string> site(molName, c->Attribute("name"));
            if (c->Attribute("id")) siteById[c->Attribute("id")] = site;
            const string numBonds = c->Attribute("numberOfBonds") ? c->Attribute("numberOfBonds") : "";
            if (!numBonds.empty() && numBonds != "0" && numBonds != "?") canBind.insert(site);
        }
        if (tag == "Bond" || tag == "AddBond" || tag == "DeleteBond") {
            if (c->Attribute("site1")) bondSiteIds.insert(c->Attribute("site1"));
            if (c->Attribute("site2")) bondSiteIds.insert(c->Attribute("site2"));
        }
        collectSitesThatCanBind(c, childMol, siteById, bondSiteIds, canBind);
    }
}

set<pair<string, string> > sitesThatCanBind(TiXmlElement *pModel)
{
    map<string, pair<string, string> > siteById;
    set<string> bondSiteIds;
    set<pair<string, string> > canBind;
    if (pModel) collectSitesThatCanBind(pModel, "", siteById, bondSiteIds, canBind);
    for (const auto &id : bondSiteIds) {
        auto found = siteById.find(id);
        if (found != siteById.end()) canBind.insert(found->second);
    }
    return canBind;
}

/*
 * Parse <ListOfEnergyPatterns> from the XML model element.
 */
bool parseEnergyPatterns(
    TiXmlElement *pModel,
    System *s,
    map<string, double> &parameter,
    bool verbose)
{
    TiXmlElement *pList = pModel->FirstChildElement("ListOfEnergyPatterns");
    if (!pList) return true;

    if (verbose) cout << "\n\tReading list of Energy Patterns..." << endl;

    double phi = 0.5;
    // BioNetGen stores energies in RT units and applies Arrhenius exponents
    // without a second RT divisor. A model parameter named RT is an ordinary
    // parameter used by expressions such as Gf/RT; it does not change this
    // convention.
    const double RT = 1.0;

    if (parameter.find("phi") != parameter.end())
        phi = parameter.find("phi")->second;
    EnergyFunction *ef = new EnergyFunction(phi, RT);
    const set<pair<string, string> > canBind = sitesThatCanBind(pModel);

    TiXmlElement *pEP;
    for (pEP = pList->FirstChildElement("EnergyPattern");
         pEP != 0; pEP = pEP->NextSiblingElement("EnergyPattern"))
    {
        if (!pEP->Attribute("id") || !pEP->Attribute("expression")) {
            cerr << "Error: EnergyPattern missing 'id' or 'expression'." << endl;
            delete ef;
            return false;
        }

        string epId = pEP->Attribute("id");
        string epExpr = pEP->Attribute("expression");

        double energyVal = 0.0;
        try { energyVal = evaluateEnergyExpression(epExpr, parameter); }
        catch (const std::exception &error) {
            cerr << "Error: cannot evaluate energy expression '" << epExpr
                 << "' for pattern " << epId << ": " << error.what() << endl;
            delete ef;
            return false;
        }

        EnergyPatternInfo epInfo;
        epInfo.id = epId;
        epInfo.energyValue = energyVal;
        epInfo.energyEvaluator = [epExpr](const std::map<std::string, double> &params) -> double {
            std::map<std::string, double> mutableParams = params;
            return evaluateEnergyExpression(epExpr, mutableParams);
        };

        TiXmlElement *pPattern = pEP->FirstChildElement("Pattern");
        if (pPattern && pPattern->Attribute("compartment")) {
            epInfo.speciesCompartment = pPattern->Attribute("compartment");
        }
        TiXmlElement *pListOfMols = pPattern
            ? pPattern->FirstChildElement("ListOfMolecules")
            : pEP->FirstChildElement("ListOfMolecules");
        if (!pListOfMols) {
            cerr << "Error: EnergyPattern " << epId << " has no ListOfMolecules." << endl;
            delete ef;
            return false;
        }

        map<string, pair<int, int> > compIdMap;
        parseEnergyMolecules(pListOfMols, epInfo, compIdMap);

        TiXmlElement *pListOfBonds = pPattern
            ? pPattern->FirstChildElement("ListOfBonds")
            : pEP->FirstChildElement("ListOfBonds");
        parseEnergyBonds(pListOfBonds, epInfo, compIdMap);

        // bngsim: "free" on a site nothing can bind always holds; drop it, so
        // that a state written on such a site (y~P, which BioNetGen writes as
        // free) next to the reaction center asks for the state alone.
        for (auto &mol : epInfo.molecules)
            for (auto &comp : mol.components)
                if (comp.isUnbound && canBind.count(make_pair(mol.typeName, comp.name)) == 0)
                    comp.isUnbound = false;

        ef->addEnergyPattern(epInfo);
    }

    if (verbose)
        cout << "\n\tParsed " << ef->getNumPatterns() << " energy pattern(s) with RT=" << RT << endl;
    s->setEnergyFunction(ef);
    return true;
}

/*
 * A model may use Arrhenius rate laws without any energy patterns.  Then every
 * reaction has dG = 0 and k = exp(-Ea0), as BioNetGen computes, so expand the
 * rule with an empty EnergyFunction instead of refusing it (#202).
 */
static EnergyFunction *energyFunctionForArrhenius(System *s)
{
    EnergyFunction *ef = s->getEnergyFunction();
    if (!ef) {
        // Same defaults as parseEnergyPatterns(); each rule supplies its own phi.
        ef = new EnergyFunction(0.5, 1.0);
        s->setEnergyFunction(ef);
    }
    return ef;
}

/*
 * Create compact or materialized reaction classes from an energy binding rule.
 */
bool createExpandedBindingReactions(
    const string &rxnName,
    double phi_val,
    double Ea0,
    MoleculeType *molType1, const string &bindSite1,
    MoleculeType *molType2, const string &bindSite2,
    System *s,
    map<string, double> &parameter,
    map<string, int> &allowedStates,
    bool blockSameComplexBinding,
    bool verbose,
    int &reaction_count,
    bool includeForward,
    bool includeReverse,
    const string &energySite1,
    const string &energySite2,
    const ArrheniusRuleContext &ruleContext)
{
    (void)parameter;
    (void)allowedStates;
    EnergyFunction *ef = energyFunctionForArrhenius(s);
    if (!ef) return false;

    string mt1Name = molType1->getName();
    string mt2Name = molType2->getName();
    const string energyBindSite1 = energySite1.empty() ? bindSite1 : energySite1;
    const string energyBindSite2 = energySite2.empty() ? bindSite2 : energySite2;

    auto isEquivalentSite = [](MoleculeType *mt, const string &site) -> bool {
        if (!mt || site.empty()) return false;
        try {
            int idx = mt->getCompIndexFromName(site);
            return idx >= 0 && mt->isEquivalentComponent(idx);
        } catch (...) {
            return mt->isEquivalentComponent(site);
        }
    };

    // bngsim: a binding of a site to the same site of the same type, where
    // the type has that site more than once (A(a,a) + A(a,a), or A(a) + A(a)
    // on A(a,a)), bound and unbound at about 1.5 times BioNetGen's rate after
    // the expansion, with no energy context needed; the same rule with a
    // plain rate law runs right.
    // NFsim names the copies of a repeated site a1, a2, ...; compare and
    // report the name the model gave them.
    auto siteClassName = [](MoleculeType *mt, const string &site) -> string {
        if (!mt) return site;
        try {
            int idx = mt->getCompIndexFromName(site);
            if (idx >= 0 && mt->isEquivalentComponent(idx))
                return mt->getEquivalenceClassComponentNameFromComponentIndex(idx);
        } catch (...) {}
        return site;
    };
    const string siteClass1 = siteClassName(molType1, bindSite1);
    if (mt1Name == mt2Name && siteClass1 == siteClassName(molType2, bindSite2) &&
        (isEquivalentSite(molType1, bindSite1) || isEquivalentSite(molType2, bindSite2))) {
        cerr << "Error: Arrhenius rule " << rxnName << " joins or separates two molecules of type "
             << mt1Name << " at site " << siteClass1 << ", which " << mt1Name
             << " has more than once; the energy expansion counts those pairs wrong." << endl;
        return false;
    }

    /* A mapping-local context can be evaluated from the selected reaction
     * mapping. Keep the materialized expansion for contexts that span both
     * reactants, have rule-level context, ring opening/closing, repeated center
     * sites, or cannot be represented by one weighted molecule. */
    EnergyBindingContext compactContext;
    bool useCompact = ef->getBindingContext(
        mt1Name, energyBindSite1, mt2Name, energyBindSite2, compactContext,
        molType1, bindSite1, molType2, bindSite2);
    if (mt1Name == mt2Name) useCompact = false;
    if (!ruleContext.siteConstraints.empty()) useCompact = false;
    if (ruleContext.reactantCompartments[0] != nullptr ||
        ruleContext.reactantCompartments[1] != nullptr) useCompact = false;
    if (ruleContext.isIntramolecularBinding) useCompact = false;
    if (includeReverse && (ruleContext.keepsProductsConnected || !ruleContext.separatesProducts))
        useCompact = false;
    if (energyBindSite1 != bindSite1 || energyBindSite2 != bindSite2) useCompact = false;
    if (isEquivalentSite(molType1, bindSite1) || isEquivalentSite(molType2, bindSite2))
        useCompact = false;

    if (useCompact) {
        int contextReactant = -1;
        for (const auto &condition : compactContext.conditions) {
            if (contextReactant < 0) contextReactant = condition.reactantIdx;
            if (condition.reactantIdx != contextReactant) {
                useCompact = false;
                break;
            }
        }
        for (const auto &term : compactContext.conditionalTerms) {
            if (term.conditionMask == 0) {
                useCompact = false;
                break;
            }
        }
        if (contextReactant != 0) useCompact = false;
    }

    if (useCompact) {
        const double activationRate = std::exp(-Ea0 / ef->getRT());
        if (!std::isfinite(activationRate) || activationRate < 0.0) {
            cerr << "Error: Arrhenius activation rate for " << rxnName
                 << " is not finite and non-negative." << endl;
            return false;
        }
        for (int direction = 0; direction < 2; direction++) {
            const bool isForward = (direction == 0);
            if ((isForward && !includeForward) ||
                (!isForward && !includeReverse)) continue;
            TemplateMolecule *t1 = new TemplateMolecule(molType1);
            TemplateMolecule *t2 = new TemplateMolecule(molType2);

            if (isForward) {
                t1->addEmptyComponent(bindSite1);
                t2->addEmptyComponent(bindSite2);
            } else {
                TemplateMolecule::bind(t1, bindSite1, "", t2, bindSite2, "");
            }

            vector<TemplateMolecule *> templates;
            templates.push_back(t1);
            if (isForward) templates.push_back(t2);

            TransformationSet *ts = new TransformationSet(templates);
            if (isForward) ts->addBindingTransform(t1, bindSite1, t2, bindSite2);
            else ts->addUnbindingTransform(
                t1, bindSite1, t2, bindSite2,
                ruleContext.separatesProducts, ruleContext.keepsProductsConnected);
            ts->setComplexBookkeeping(blockSameComplexBinding);
            ts->finalize();

            /* Pull out the activation-only term as DOR's base rate.  The
             * EnergyRxnClass supplies the context factor for each mapping. */
            string directionName = rxnName + (isForward ? "_fwd" : "_rev");
            EnergyRxnClass *r = new EnergyRxnClass(
                directionName, activationRate, "", ts, 0, compactContext,
                phi_val, ef->getRT(), isForward, s);
            r->setLiveEnergyExpressions(ruleContext.phiExpr, ruleContext.ea0Expr, Ea0);

            s->addReaction(r);
            reaction_count++;

            if (verbose) {
                cout << "\t  Created compact "
                     << (isForward ? "forward" : "reverse")
                     << " rule: " << directionName
                     << " (mapping-local Arrhenius context)" << endl;
            }
        }
        return true;
    }

    // Run materialized expansion for general contexts.
    vector<ExpandedRuleInfo> expanded;
    try {
        expanded = ef->expandBindingRule(
            rxnName, Ea0, phi_val, mt1Name, energyBindSite1, mt2Name, energyBindSite2,
            molType1, bindSite1, molType2, bindSite2);
    } catch (const std::exception &error) {
        cerr << "Error: " << error.what() << endl;
        return false;
    }

    for (const auto &rule : expanded) {
        if ((rule.isForward && !includeForward) ||
            (!rule.isForward && !includeReverse)) continue;
        if (!variantCompatibleWithRuleContext(rule, ruleContext)) continue;
        if (!std::isfinite(rule.rate) || rule.rate < 0.0) {
            cerr << "Error: Arrhenius rate for " << rule.name
                 << " is not finite and non-negative." << endl;
            return false;
        }

        TemplateMolecule *t1 = new TemplateMolecule(molType1);
        TemplateMolecule *t2 = new TemplateMolecule(molType2);
        TransformationSet *ts = nullptr;
        try {
            if (ruleContext.reactantCompartments[0] != nullptr)
                t1->setCompartment(ruleContext.reactantCompartments[0]);
            if (ruleContext.reactantCompartments[1] != nullptr)
                t2->setCompartment(ruleContext.reactantCompartments[1]);

            if (rule.isForward) {
                t1->addEmptyComponent(bindSite1);
                t2->addEmptyComponent(bindSite2);
                if (ruleContext.isIntramolecularBinding) {
                    t1->addConnectedTo(t2, 0, true);
                    t2->addConnectedTo(t1, 0, true);
                }
            } else {
                TemplateMolecule::bind(t1, bindSite1, "", t2, bindSite2, "");
            }

            if (!applyConstraintsToTemplates(rule, ruleContext, t1, t2, s)) {
                cerr << "Error: Arrhenius rule variant " << rule.name
                     << " has a context NFsim cannot put on its reactant templates"
                     << " (a condition on one of two sites of one name, or"
                     << " compartments that conflict)." << endl;
                return false;
            }

            vector<TemplateMolecule *> templates;
            templates.push_back(t1);
            if (rule.isForward && !ruleContext.isIntramolecularBinding) {
                templates.push_back(t2);
            }

            ts = new TransformationSet(templates);
            if (rule.isForward) ts->addBindingTransform(t1, bindSite1, t2, bindSite2);
            else ts->addUnbindingTransform(
                t1, bindSite1, t2, bindSite2,
                ruleContext.separatesProducts, ruleContext.keepsProductsConnected);

            ts->setComplexBookkeeping(blockSameComplexBinding);
            ts->finalize();
        } catch (const std::exception &error) {
            cerr << "Error expanding Arrhenius rule " << rule.name << ": " << error.what() << endl;
            delete ts;
            return false;
        }

        double rate = rule.rate;
        BasicRxnClass *r = new BasicRxnClass(rule.name, rate, "", ts, s);

        // Apply bimolecular compartment volume scaling (matching NFinput.cpp).
        if (ts->getNreactants() > 1 && s->getNumCompartments() > 0) {
            Compartment *c0 = ruleContext.reactantCompartments[0];
            Compartment *c1 = ruleContext.reactantCompartments[1];
            const bool hasWildcardCompartment = (c0 == nullptr || c1 == nullptr);
            if (hasWildcardCompartment && !s->hasStaticUnitSizedCompartments()) {
                cerr << "Error: Arrhenius reaction " << rule.name
                     << " has wildcard reactant compartments; NFsim cannot preserve its "
                     << "volume-dependent rate conversion unless all compartments are static unit size."
                     << endl;
                delete r;
                return false;
            }
            if (!hasWildcardCompartment) {
                vector<Compartment *> surfaceCompartments, volumeCompartments;
                Compartment *reactantComps[2] = {c0, c1};
                for (int i = 0; i < 2; ++i) {
                    if (reactantComps[i]->getSpatialDimensions() == 2) {
                        surfaceCompartments.push_back(reactantComps[i]);
                    } else if (reactantComps[i]->getSpatialDimensions() == 3) {
                        volumeCompartments.push_back(reactantComps[i]);
                    } else {
                        cerr << "Error: Arrhenius reaction " << rule.name
                             << " uses a reactant compartment dimension "
                             << reactantComps[i]->getSpatialDimensions()
                             << " unsupported for volume conversion." << endl;
                        delete r;
                        return false;
                    }
                }
                vector<Compartment *> convertedCompartments;
                if (!surfaceCompartments.empty()) {
                    convertedCompartments.insert(
                        convertedCompartments.end(),
                        surfaceCompartments.begin() + 1,
                        surfaceCompartments.end());
                    convertedCompartments.insert(
                        convertedCompartments.end(),
                        volumeCompartments.begin(),
                        volumeCompartments.end());
                } else if (!volumeCompartments.empty()) {
                    convertedCompartments.insert(
                        convertedCompartments.end(),
                        volumeCompartments.begin() + 1,
                        volumeCompartments.end());
                }
                for (size_t i = 0; i < convertedCompartments.size(); ++i) {
                    double size = convertedCompartments[i]->getSize();
                    if (s->getNumberPerQuantityUnit() > 0.0) {
                        size *= s->getNumberPerQuantityUnit();
                    }
                    if (!std::isfinite(size) || size <= 0.0) {
                        cerr << "Error: Arrhenius reaction " << rule.name
                             << " has a non-positive or non-finite compartment size." << endl;
                        delete r;
                        return false;
                    }
                }
                r->setReactantVolumeCompartments(convertedCompartments);
            }
        }

        attachLiveArrheniusRateExpression(
            r, s, rule.isForward, phi_val, Ea0, ef->getRT(),
            rule.activePatternContributions, ruleContext);

        s->addReaction(r);
        reaction_count++;

        if (verbose) {
            cout << "\t  Created " << (rule.isForward ? "forward" : "reverse")
                 << " rule: " << rule.name << "  rate=" << rate << endl;
        }
    }
    return true;
}

bool createExpandedStateChangeReactions(
    const string &rxnName,
    double phi_val,
    double Ea0,
    MoleculeType *molType,
    const string &component,
    const string &stateFrom,
    const string &stateTo,
    System *s,
    bool blockSameComplexBinding,
    bool verbose,
    int &reaction_count,
    bool includeForward,
    bool includeReverse,
    const string &energyComponent,
    const ArrheniusRuleContext &ruleContext)
{
    EnergyFunction *ef = energyFunctionForArrhenius(s);
    if (!ef || !molType || stateFrom.empty() || stateTo.empty()) return false;

    const string energyStateComp = energyComponent.empty() ? component : energyComponent;
    vector<ExpandedRuleInfo> expanded;
    try {
        expanded = ef->expandStateChangeRule(
            rxnName, Ea0, phi_val, molType->getName(), energyStateComp,
            stateFrom, stateTo, molType, component);
    } catch (const std::exception &error) {
        cerr << "Error: " << error.what() << endl;
        return false;
    }

    bool createdAny = false;
    for (const auto &rule : expanded) {
        if ((rule.isForward && !includeForward) ||
            (!rule.isForward && !includeReverse)) continue;
        if (!variantCompatibleWithRuleContext(rule, ruleContext)) continue;

        const string &fromState = rule.isForward ? stateFrom : stateTo;
        const string &toState = rule.isForward ? stateTo : stateFrom;
        if (molType->isEquivalentComponent(component)) return false;

        TemplateMolecule *templateMolecule = new TemplateMolecule(molType);
        TransformationSet *transformations = nullptr;
        try {
            if (ruleContext.reactantCompartments[0] != nullptr)
                templateMolecule->setCompartment(ruleContext.reactantCompartments[0]);
            templateMolecule->addComponentConstraint(component, fromState);
            if (!applyConstraintsToTemplates(rule, ruleContext, templateMolecule, nullptr, s)) {
                cerr << "Error: Arrhenius rule variant " << rule.name
                     << " has a context NFsim cannot put on its reactant template"
                     << " (a condition on one of two sites of one name, or"
                     << " compartments that conflict)." << endl;
                return false;
            }

            vector<TemplateMolecule *> templates(1, templateMolecule);
            transformations = new TransformationSet(templates);
            if (!transformations->addStateChangeTransform(
                    templateMolecule, component, toState)) {
                delete transformations;
                return false;
            }
            transformations->setComplexBookkeeping(blockSameComplexBinding);
            transformations->finalize();
        } catch (const std::exception &error) {
            cerr << "Error expanding Arrhenius state-change rule " << rule.name
                 << ": " << error.what() << endl;
            delete transformations;
            return false;
        }

        if (!std::isfinite(rule.rate) || rule.rate < 0.0) {
            delete transformations;
            return false;
        }
        BasicRxnClass *reaction = new BasicRxnClass(
            rule.name, rule.rate, "", transformations, s);
        attachLiveArrheniusRateExpression(
            reaction, s, rule.isForward, phi_val, Ea0, ef->getRT(),
            rule.activePatternContributions, ruleContext);
        s->addReaction(reaction);
        ++reaction_count;
        createdAny = true;
        if (verbose)
            cout << "\t  Created " << (rule.isForward ? "forward" : "reverse")
                 << " state-change rule: " << rule.name
                 << "  rate=" << rule.rate << endl;
    }
    return createdAny || !expanded.empty();
}

} // namespace NFinput
