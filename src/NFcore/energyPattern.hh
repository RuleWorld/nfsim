/*
 * energyPattern.hh
 *
 * Energy-based BioNetGen (eBNGL) support for NFsim.
 *
 * Implements the energy rule expansion algorithm from:
 *   Sekar, J. A. P. (2015). "Rule-based Modeling of Cell Signaling."
 *   PhD Dissertation, University of Pittsburgh, Chapter 3.
 *
 * The key insight (Corollary 3.3-43): only energy pattern embeddings
 * that overlap with the reaction center contribute to ΔG. NFsim keeps
 * the materialized expansion for general contexts and also supports a
 * compact mapping-local representation for factorized contexts, avoiding
 * runtime reconstruction of the occupied complex or rejection sampling.
 *
 * Architecture:
 *   1. EnergyPatternInfo  — lightweight descriptor parsed from XML,
 *                           used for expansion analysis
 *   2. EnergyFunction     — holds all energy patterns + parameters,
 *                           drives the expansion
 *   3. ExpandedRuleInfo   — output of the materialized expansion: a
 *                           conventional rule with exact Arrhenius rate
 *   4. EnergyBindingContext — compact context terms for incremental binding
 *                             and unbinding evaluation
 *
 * Authors: Achyudhan Kutuva, James R. Faeder
 */

#ifndef ENERGYPATTERN_HH_
#define ENERGYPATTERN_HH_

#include <string>
#include <vector>
#include <map>
#include <set>
#include <tuple>
#include <utility>
#include <cstdint>
#include <cmath>
#include <functional>

namespace NFcore {

    class System;
    class TemplateMolecule;
    class MoleculeType;
    class TransformationSet;

    /*
     * Lightweight description of one molecule within an energy pattern.
     * Parsed directly from XML — no TemplateMolecule needed.
     */
    struct EpMolecule {
        std::string typeName;     // e.g. "S"
        std::string xmlId;        // molecule id within the pattern XML
        std::string compartment;  // optional compartment constraint, e.g. "PM"

        // Components mentioned in this molecule within the pattern.
        struct CompInfo {
            std::string name;              // component name, e.g. "A"
            std::string bondPartnerId;     // xmlId of partner mol, or "" if free/wildcard
            bool        isBound = false;   // true if pattern requires this comp bound
            std::string stateConstraint;   // internal state constraint, or "" if none
            bool        isWildcardBound = false; // true if pattern specifies !+ wildcard bond
            bool        isUnbound = false;       // true if pattern explicitly requires unbound site
        };
        std::vector<CompInfo> components;
    };

    /*
     * Lightweight description of an energy pattern parsed from XML.
     * Contains enough info to analyze overlaps with reaction centers
     * and determine context conditions for rule expansion.
     */
    struct EnergyPatternInfo {
        std::string id;           // pattern id from XML
        double      energyValue;  // Gibbs free energy of formation
        std::string speciesCompartment; // optional species-prefix compartment
        std::vector<EpMolecule> molecules;

        // Bond pairs within this pattern: (mol_idx_1, comp_idx_1, mol_idx_2, comp_idx_2)
        struct Bond {
            int mol1, comp1, mol2, comp2;
        };
        std::vector<Bond> bonds;

        // Optional live parameter evaluator for RNF set/update refresh
        std::function<double(const std::map<std::string, double>&)> energyEvaluator;
    };

    /*
     * Describes a "context condition" — an additional constraint on a
     * reactant component that must be resolved during expansion.
     *
     * For example, if an energy pattern requires S(A!1,B!2).A(s!1).B(s!2),
     * and the reaction center is the A-s bond, then the context condition
     * is: "S.B must be bound to B.s".
     */
    struct ContextCondition {
        enum class Kind { Bond, State, Unbound, Compartment };

        std::string molType;         // molecule type name (e.g. "S")
        int         reactantIdx = 0; // which reactant (0 or 1) this is on
        std::string compName;        // concrete component name (e.g. "B" or "c1")
        bool        isCenterSite = false; // true if condition is on the reaction-center site itself
        // The partner type and site, if the condition requires a specific bond
        std::string partnerType;     // e.g. "B" (empty for wildcard !+)
        std::string partnerComp;     // e.g. "s"
        // Which energy pattern(s) this condition gates
        std::vector<int> gatedPatternIndices;
        Kind        kind = Kind::Bond;
        std::string stateValue;      // for Kind::State: required state; for Kind::Compartment: required compartment
        std::vector<std::pair<std::string, std::string> > partnerStates; // for Kind::Bond: partner (comp, state)
        std::string partnerCompartment; // for Kind::Bond: optional partner compartment constraint
    };

    /*
     * Output of the expansion: one conventional rule with a fixed rate
     * (and active pattern contributions for live RNF parameter refresh).
     */
    struct ExpandedRuleInfo {
        std::string name;
        double      rate;
        double      deltaG;
        bool        isForward;  // true = binding, false = unbinding (for reversible rules)

        // Context constraints to add to reactant templates.
        struct ContextConstraint {
            int         reactantIdx = 0;
            std::string compName;
            bool        mustBeBound = false;
            bool        isCenterSite = false;
            ContextCondition::Kind kind = ContextCondition::Kind::Bond;
            std::string stateValue;
            std::string partnerType;
            std::string partnerComp;
            std::vector<std::pair<std::string, std::string> > partnerStates;
            std::string partnerCompartment;
        };
        std::vector<ContextConstraint> constraints;

        // Signed pattern contributions (patternIndex, +1.0 / -1.0) active in this variant,
        // used to recompute deltaG live under RNF set/update.
        std::vector<std::pair<int, double> > activePatternContributions;
    };

    /*
     * Compact representation of the context-dependent part of a binding
     * energy rule.  The legacy path materializes one ExpandedRuleInfo for
     * every boolean context combination.  A factorized rule can instead keep
     * these terms and evaluate the matching rate factor for the selected
     * mapping only.
     */
    struct EnergyPatternTerm {
        double energyValue;
        std::uint64_t conditionMask;
        int sourcePatternIndex = -1;
    };

    struct EnergyBindingContext {
        double baseEnergy;
        std::vector<ContextCondition> conditions;
        std::vector<EnergyPatternTerm> conditionalTerms;
        std::vector<int> basePatternIndices;
    };

    /*
     * EnergyFunction: holds all parsed energy patterns and parameters,
     * and implements the Sekar expansion algorithm.
     */
    class EnergyFunction {
    public:
        EnergyFunction(double phi, double RT);
        ~EnergyFunction();

        double getPhi() const { return phi; }
        double getRT()  const { return RT; }

        void addEnergyPattern(const EnergyPatternInfo &ep);
        void updateEnergiesFromSystem(const System *s);
        int  getNumPatterns() const { return (int)patterns.size(); }
        const EnergyPatternInfo& getPattern(int i) const { return patterns[i]; }

        /*
         * Build the compact context descriptor used by the incremental
         * binding path.  A false return leaves the caller free to use the
         * materialized expansion for unsupported context topologies.
         */
        bool getBindingContext(
            const std::string &molType1, const std::string &bindSite1,
            const std::string &molType2, const std::string &bindSite2,
            EnergyBindingContext &context,
            const MoleculeType *mt1 = nullptr,
            const std::string &runtimeSite1 = "",
            const MoleculeType *mt2 = nullptr,
            const std::string &runtimeSite2 = ""
        ) const;

        /*
         * Core expansion algorithm (Sekar §3.4).
         *
         * Given a binding energy rule:
         *   reactantMolTypes[0](bindSites[0]) + reactantMolTypes[1](bindSites[1])
         *     <-> reactantMolTypes[0](bindSites[0]!1).reactantMolTypes[1](bindSites[1]!1)
         *
         * Returns the set of expanded rules (forward + reverse) with
         * pre-computed Arrhenius rate constants.
         */
        std::vector<ExpandedRuleInfo> expandBindingRule(
            const std::string &rxnName,
            double Ea0,
            double phi,
            const std::string &molType1, const std::string &bindSite1,
            const std::string &molType2, const std::string &bindSite2,
            const MoleculeType *mt1 = nullptr,
            const std::string &runtimeSite1 = "",
            const MoleculeType *mt2 = nullptr,
            const std::string &runtimeSite2 = ""
        ) const;

        /*
         * Expansion for unimolecular state-change rules:
         *   molType(comp~stateFrom) <-> molType(comp~stateTo)
         */
        std::vector<ExpandedRuleInfo> expandStateChangeRule(
            const std::string &rxnName,
            double Ea0,
            double phi,
            const std::string &molType, const std::string &comp,
            const std::string &stateFrom, const std::string &stateTo,
            const MoleculeType *mt = nullptr,
            const std::string &runtimeComp = ""
        ) const;

    private:
        using BindingPatternKey =
            std::tuple<std::string, std::string, std::string, std::string>;
        using StatePatternKey = std::pair<std::string, std::string>;

        double phi;   // Default distribution parameter (typically 0.5)
        double RT;    // Gas constant × Temperature

        std::vector<EnergyPatternInfo> patterns;
        std::map<BindingPatternKey, std::vector<int> > bindingPatternIndex;
        std::map<StatePatternKey, std::vector<int> > siteBondPatternIndex;
        std::map<StatePatternKey, std::vector<int> > statePatternIndex;

        void findRelevantPatternsForBinding(
            const std::string &molType1, const std::string &bindSite1,
            const std::string &molType2, const std::string &bindSite2,
            std::vector<int> &relevant
        ) const;

        void findRelevantPatternsForStateChange(
            const std::string &molType, const std::string &comp,
            std::vector<int> &relevant
        ) const;

        double computeForwardRate(double Ea0, double deltaG, double phiVal) const {
            return std::exp(-(Ea0 + phiVal * deltaG) / RT);
        }
        double computeReverseRate(double Ea0, double deltaG, double phiVal) const {
            return std::exp(-(Ea0 + (phiVal - 1.0) * deltaG) / RT);
        }
    };

} // namespace NFcore

#endif /* ENERGYPATTERN_HH_ */
