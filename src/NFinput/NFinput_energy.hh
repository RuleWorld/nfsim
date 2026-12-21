/*
 * NFinput_energy.hh
 *
 * Declarations for energy pattern parsing and Arrhenius rule expansion.
 * Called from NFinput.cpp during model initialization.
 */

#ifndef NFINPUT_ENERGY_HH_
#define NFINPUT_ENERGY_HH_

#include "../NFcore/NFcore.hh"
#include "../NFcore/energyPattern.hh"
#include "TinyXML/tinyxml.h"

#include <functional>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>

namespace NFinput {

    /*
     * Rule-level site constraint (state, bond occupancy, or explicit 1-hop
     * spectator bond) preserved across Arrhenius rule expansion.
     */
    struct ArrheniusRuleSiteConstraint {
        int reactantIdx = 0;       // 0 or 1
        std::string compName;      // concrete component name on reactant
        std::string stateName;     // non-empty if rule requires exact state
        bool requireEmpty = false; // true if rule requires unbound site (numberOfBonds="0")
        bool requireBound = false; // true if rule requires !+ bound site (numberOfBonds="+")
        // Optional explicit 1-hop spectator bond from the rule's own reactant pattern
        std::string partnerType;
        std::string partnerComp;
        std::vector<std::pair<std::string, std::string> > partnerStates;
        std::string partnerCompartment;
    };

    /*
     * Optional rule-level context forwarded into Arrhenius expansion:
     *   - siteConstraints: extra state/bond constraints on reactants
     *   - reactantCompartments: reactant compartment matching constraints
     *   - separatesProducts / keepsProductsConnected: DeleteBond product relation
     *   - isIntramolecularBinding: AddBond within a single reactant pattern (ring closing)
     *   - phiExpr / ea0Expr: live parameter evaluators for RNF set/update
     */
    struct ArrheniusRuleContext {
        std::vector<ArrheniusRuleSiteConstraint> siteConstraints;
        NFcore::Compartment *reactantCompartments[2] = {nullptr, nullptr};
        bool separatesProducts = true;
        bool keepsProductsConnected = false;
        bool isIntramolecularBinding = false;
        std::function<double()> phiExpr;
        std::function<double()> ea0Expr;
    };

    /*
     * Evaluate a parameter-dependent energy/rate expression via mu::Parser.
     */
    double evaluateEnergyExpression(
        const std::string &expression,
        std::map<std::string, double> &parameters);

    /*
     * Parse <ListOfEnergyPatterns> from the model XML.
     * Creates an EnergyFunction on the System if patterns exist.
     * Call this AFTER initParameters() and BEFORE initReactionRules().
     */
    /*
     * bngsim: the (molecule type, site) pairs the model can ever bind: each
     * component written with a bond or !+ anywhere in the XML, and each site
     * a Bond, AddBond or DeleteBond names.  BioNetGen writes a site with a
     * state and no bond, such as y~P on a phosphorylation site, as free; at a
     * site outside this set nothing is ever bound, so "free" always holds.
     */
    std::set<std::pair<std::string, std::string> > sitesThatCanBind(TiXmlElement *pModel);

    bool parseEnergyPatterns(
        TiXmlElement *pModel,
        NFcore::System *s,
        std::map<std::string, double> &parameter,
        bool verbose);

    /*
     * Create compact or materialized reaction classes for a binding energy
     * rule. Call this from initReactionRules() when rateLawType=="Arrhenius".
     */
    bool createExpandedBindingReactions(
        const std::string &rxnName,
        double phi_val,
        double Ea0,
        NFcore::MoleculeType *molType1, const std::string &bindSite1,
        NFcore::MoleculeType *molType2, const std::string &bindSite2,
        NFcore::System *s,
        std::map<std::string, double> &parameter,
        std::map<std::string, int> &allowedStates,
        bool blockSameComplexBinding,
        bool verbose,
        int &reaction_count,
        bool includeForward = true,
        bool includeReverse = true,
        const std::string &energySite1 = "",
        const std::string &energySite2 = "",
        const ArrheniusRuleContext &ruleContext = ArrheniusRuleContext());

    bool createExpandedStateChangeReactions(
        const std::string &rxnName,
        double phi_val,
        double Ea0,
        NFcore::MoleculeType *molType,
        const std::string &component,
        const std::string &stateFrom,
        const std::string &stateTo,
        NFcore::System *s,
        bool blockSameComplexBinding,
        bool verbose,
        int &reaction_count,
        bool includeForward = true,
        bool includeReverse = true,
        const std::string &energyComponent = "",
        const ArrheniusRuleContext &ruleContext = ArrheniusRuleContext());

} // namespace NFinput

#endif /* NFINPUT_ENERGY_HH_ */
