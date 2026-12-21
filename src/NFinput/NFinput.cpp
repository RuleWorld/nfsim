#include "NFinput.hh"
#include "NFinput_energy.hh"
#include "../NFcore/compartment.hh"


#include <algorithm>
#include <cmath>
#include <climits>
#include <unordered_set>


using namespace NFinput;
using namespace std;
using namespace NFcore;

namespace {
static bool isReverseArrheniusStateDirection(TiXmlElement *rule);
static bool isPairedArrheniusUnbindingDirection(TiXmlElement *rule);

// BNG writes a component's post-state-change value into the product pattern
// as well as into the StateChange operation.  For an integer component the
// operation's PLUS/MINUS is relative, so the product annotation is not an
// absolute allowed state and cannot be used as a template constraint.  Accept
// it only when the rule has the matching StateChange; the operation remains
// responsible for the actual state change.
static bool isRelativeProductStateAnnotation(TiXmlElement *component,
		MoleculeType *moltype)
{
	if (!component || !moltype || !component->Attribute("id") ||
			!component->Attribute("name") || !component->Attribute("state"))
		return false;
	const string state = component->Attribute("state");
	if (state != "PLUS" && state != "MINUS") return false;
	if (!moltype->isIntegerComponent(string(component->Attribute("name"))))
		return false;

	TiXmlNode *node = component->Parent();
	bool inProductPattern = false;
	while (node && !(node->ToElement() &&
			string(node->ToElement()->Value()) == "ReactionRule")) {
		if (node->ToElement() &&
				string(node->ToElement()->Value()) == "ProductPattern")
			inProductPattern = true;
		node = node->Parent();
	}
	if (!node || !inProductPattern) return false;
	TiXmlElement *rule = node->ToElement();

	// The StateChange names the reactant site, so find the mapped source of
	// this product component before comparing.
	TiXmlElement *map = rule->FirstChildElement("Map");
	string sourceSite;
	for (TiXmlElement *item = map ? map->FirstChildElement("MapItem") : NULL;
			item; item = item->NextSiblingElement("MapItem")) {
		if (item->Attribute("targetID") && item->Attribute("sourceID") &&
				string(item->Attribute("targetID")) == component->Attribute("id")) {
			sourceSite = item->Attribute("sourceID");
			break;
		}
	}
	if (sourceSite.empty()) return false;

	TiXmlElement *ops = rule->FirstChildElement("ListOfOperations");
	for (TiXmlElement *op = ops ? ops->FirstChildElement("StateChange") : NULL;
			op; op = op->NextSiblingElement("StateChange")) {
		if (op->Attribute("site") && op->Attribute("finalState") &&
				string(op->Attribute("site")) == sourceSite &&
				string(op->Attribute("finalState")) == state)
			return true;
	}
	return false;
}
}



// Pattern compartments default molecule compartments (RuleWorld/nfsim#106).
static bool resolvePatternCompartment(TiXmlNode *node, System *system,
                                      Compartment *&compartment) {
    TiXmlElement *pattern = node ? node->ToElement() : NULL;
    if (!pattern || !pattern->Attribute("compartment")) return true;
    const string name = pattern->Attribute("compartment");
    compartment = system->getCompartment(name);
    if (compartment) return true;
    cerr << "Error: pattern refers to unknown compartment '" << name << "'." << endl;
    return false;
}

component::component(TemplateMolecule *t, string name)
{
	mt=0;
	uniqueId="";
	symPermutationName="";
	numOfBondsLabel="";
	stateConstraintLabel="";


	this->t=t;
	this->name = name;
}

component::component(MoleculeType *mt, string name)
{
	t=0;
	uniqueId="";
	symPermutationName="";
	numOfBondsLabel="";
	stateConstraintLabel="";

	this->mt=mt;
	this->name = name;
}

component::~component()
{
	t=0;
	mt=0;
}



// Returns true if the model declares any Species-typed observable. Species
// observables are tallied by iterating complexes, so the System must track
// complexes (useComplex) for their counts to be correct. Detecting this from
// the XML before the System is constructed lets complex tracking be enabled
// independently of the -bscb policy.
static bool modelHasSpeciesObservable(TiXmlElement *pModel)
{
	if (pModel == NULL) return false;
	TiXmlElement *pListOfObservables = pModel->FirstChildElement("ListOfObservables");
	if (pListOfObservables == NULL) return false;
	for (TiXmlElement *pObs = pListOfObservables->FirstChildElement("Observable");
			pObs != NULL; pObs = pObs->NextSiblingElement("Observable"))
	{
		const char *type = pObs->Attribute("type");
		if (type != NULL && string(type) == "Species") return true;
	}
	return false;
}


// Returns true if the molecules listed under pListOfMols are not all joined by
// the pattern's own bonds, as in A().B(). readPattern() links such molecules
// with connectedTo and asks for complex bookkeeping. This makes the same test on
// the XML, so the answer is known before the System is constructed.
static bool patternIsDisjoint(TiXmlElement *pListOfMols)
{
	if (pListOfMols == NULL) return false;

	// every molecule starts in its own set; remember which molecule owns each component
	vector <int> setOfMolecule;
	map <string,int> moleculeOfComponent;
	for (TiXmlElement *pMol = pListOfMols->FirstChildElement("Molecule");
			pMol != NULL; pMol = pMol->NextSiblingElement("Molecule"))
	{
		int molIndex = (int)setOfMolecule.size();
		setOfMolecule.push_back(molIndex);
		TiXmlElement *pListOfComps = pMol->FirstChildElement("ListOfComponents");
		if (pListOfComps == NULL) continue;
		for (TiXmlElement *pComp = pListOfComps->FirstChildElement("Component");
				pComp != NULL; pComp = pComp->NextSiblingElement("Component"))
		{
			const char *compId = pComp->Attribute("id");
			if (compId != NULL) moleculeOfComponent[compId] = molIndex;
		}
	}
	if (setOfMolecule.size() < 2) return false;

	// merge the sets of the two molecules at the ends of each bond
	TiXmlElement *pListOfBonds = pListOfMols->NextSiblingElement("ListOfBonds");
	if (pListOfBonds != NULL)
	{
		for (TiXmlElement *pBond = pListOfBonds->FirstChildElement("Bond");
				pBond != NULL; pBond = pBond->NextSiblingElement("Bond"))
		{
			const char *site1 = pBond->Attribute("site1");
			const char *site2 = pBond->Attribute("site2");
			if (site1 == NULL || site2 == NULL) continue;
			map <string,int>::iterator mol1 = moleculeOfComponent.find(site1);
			map <string,int>::iterator mol2 = moleculeOfComponent.find(site2);
			if (mol1 == moleculeOfComponent.end() || mol2 == moleculeOfComponent.end()) continue;
			int keep = setOfMolecule[mol1->second];
			int drop = setOfMolecule[mol2->second];
			if (keep == drop) continue;
			for (unsigned int i = 0; i < setOfMolecule.size(); ++i)
				if (setOfMolecule[i] == drop) setOfMolecule[i] = keep;
		}
	}

	for (unsigned int i = 1; i < setOfMolecule.size(); ++i)
		if (setOfMolecule[i] != setOfMolecule[0]) return true;
	return false;
}


// Returns true if any child of pParent with the given tag holds a disjoint pattern.
static bool anyPatternIsDisjoint(TiXmlElement *pParent, const char *patternTag)
{
	if (pParent == NULL) return false;
	for (TiXmlElement *pPattern = pParent->FirstChildElement(patternTag);
			pPattern != NULL; pPattern = pPattern->NextSiblingElement(patternTag))
	{
		if (patternIsDisjoint(pPattern->FirstChildElement("ListOfMolecules"))) return true;
	}
	return false;
}


// Returns true if an observable pattern is marked {MatchOnce} (matchOnce="1").
static bool patternIsMatchOnce(TiXmlElement *pPattern)
{
	const char *moVal = pPattern->Attribute("matchOnce");
	if (moVal == NULL) return false;
	string value = moVal;
	return value == "1" || value == "true" || value == "True";
}


// bngsim: returns true if a reaction rule has a reactant pattern that none of
// its operations names. ReactionClass counts such a pure context reactant once
// per complex, as BNG does, but only while complexes are tracked: without
// bookkeeping it counted each match, so a complex holding the pattern twice
// doubled the rate. An operation names a pattern by its id or by the id of a
// molecule or component inside it, which BNG writes with the pattern's id and
// an underscore in front.
static bool modelHasPureContextReactant(TiXmlElement *pModel)
{
	if (pModel == NULL) return false;
	TiXmlElement *pListOfReactionRules = pModel->FirstChildElement("ListOfReactionRules");
	if (pListOfReactionRules == NULL) return false;
	static const char * const named[] = { "site", "site1", "site2", "id" };
	for (TiXmlElement *pRxnRule = pListOfReactionRules->FirstChildElement("ReactionRule");
			pRxnRule != NULL; pRxnRule = pRxnRule->NextSiblingElement("ReactionRule"))
	{
		vector <string> ids;
		TiXmlElement *pListOfOps = pRxnRule->FirstChildElement("ListOfOperations");
		if (pListOfOps != NULL)
		{
			for (TiXmlElement *pOp = pListOfOps->FirstChildElement(); pOp != NULL;
					pOp = pOp->NextSiblingElement())
			{
				for (unsigned int a = 0; a < 4; ++a)
				{
					const char *id = pOp->Attribute(named[a]);
					if (id != NULL) ids.push_back(id);
				}
			}
		}
		TiXmlElement *pListOfReactants = pRxnRule->FirstChildElement("ListOfReactantPatterns");
		if (pListOfReactants == NULL) continue;
		for (TiXmlElement *pReactant = pListOfReactants->FirstChildElement("ReactantPattern");
				pReactant != NULL; pReactant = pReactant->NextSiblingElement("ReactantPattern"))
		{
			const char *patternId = pReactant->Attribute("id");
			if (patternId == NULL) continue;
			const string own = patternId;
			const string prefix = own + "_";
			bool named_by_an_operation = false;
			for (unsigned int i = 0; i < ids.size() && !named_by_an_operation; ++i)
				named_by_an_operation = ids[i] == own || ids[i].compare(0, prefix.size(), prefix) == 0;
			if (!named_by_an_operation) return true;
		}
	}
	return false;
}


// Returns true if the model holds anything else that makes the reader ask for
// complex bookkeeping while it is loading: a Molecules observable with a
// stoichiometric constraint or a {MatchOnce} pattern, or a disjoint pattern in
// an observable, a reactant pattern or an include/exclude filter.
//
// The reader used to switch bookkeeping on at the point where it met one of
// these, by which time the seed molecules already existed. System::setUsingComplex
// then gave every one of them a complex of its own and left their cached
// useComplex flag false, so the System believed it was tracking complexes that
// were never merged. Complex-scoped local functions were evaluated on single
// molecules as a result, and a model's kinetics changed when such a pattern was
// added to it. Deciding here, before the System is constructed, removes the late
// switch.
//
// Product patterns are deliberately left out. They are never matched against
// molecules, so they cannot need bookkeeping; see readTemplatePattern().
static bool modelNeedsComplexBookkeepingForPatterns(TiXmlElement *pModel)
{
	if (pModel == NULL) return false;

	TiXmlElement *pListOfObservables = pModel->FirstChildElement("ListOfObservables");
	if (pListOfObservables != NULL)
	{
		for (TiXmlElement *pObs = pListOfObservables->FirstChildElement("Observable");
				pObs != NULL; pObs = pObs->NextSiblingElement("Observable"))
		{
			TiXmlElement *pListOfPatterns = pObs->FirstChildElement("ListOfPatterns");
			if (pListOfPatterns == NULL) continue;
			for (TiXmlElement *pPattern = pListOfPatterns->FirstChildElement("Pattern");
					pPattern != NULL; pPattern = pPattern->NextSiblingElement("Pattern"))
			{
				if (pPattern->Attribute("relation")) return true;
				// counted per complex (issue #163)
				if (patternIsMatchOnce(pPattern)) return true;
			}
			if (anyPatternIsDisjoint(pListOfPatterns, "Pattern")) return true;
		}
	}

	TiXmlElement *pListOfReactionRules = pModel->FirstChildElement("ListOfReactionRules");
	if (pListOfReactionRules != NULL)
	{
		static const char * const filterLists[] = {
			"ListOfExcludeReactants", "ListOfIncludeReactants",
			"ListOfExcludeProducts", "ListOfIncludeProducts" };
		for (TiXmlElement *pRxnRule = pListOfReactionRules->FirstChildElement("ReactionRule");
				pRxnRule != NULL; pRxnRule = pRxnRule->NextSiblingElement("ReactionRule"))
		{
			if (anyPatternIsDisjoint(pRxnRule->FirstChildElement("ListOfReactantPatterns"),
					"ReactantPattern")) return true;
			for (unsigned int f = 0; f < 4; ++f)
			{
				for (TiXmlElement *pFilter = pRxnRule->FirstChildElement(filterLists[f]);
						pFilter != NULL; pFilter = pFilter->NextSiblingElement(filterLists[f]))
				{
					if (anyPatternIsDisjoint(pFilter, "Pattern")) return true;
				}
			}
		}
	}
	return false;
}


// Returns the id of the reactant molecule that owns a component of a rule, or
// an empty string if no reactant molecule does.
static string reactantMoleculeOfComponent(TiXmlElement *pRxnRule, const string &compId)
{
	if (pRxnRule == NULL) return "";
	TiXmlElement *pListOfReactantPatterns = pRxnRule->FirstChildElement("ListOfReactantPatterns");
	if (pListOfReactantPatterns == NULL) return "";
	for (TiXmlElement *pReactant = pListOfReactantPatterns->FirstChildElement("ReactantPattern");
			pReactant != NULL; pReactant = pReactant->NextSiblingElement("ReactantPattern"))
	{
		TiXmlElement *pListOfMols = pReactant->FirstChildElement("ListOfMolecules");
		if (pListOfMols == NULL) continue;
		for (TiXmlElement *pMol = pListOfMols->FirstChildElement("Molecule");
				pMol != NULL; pMol = pMol->NextSiblingElement("Molecule"))
		{
			const char *molId = pMol->Attribute("id");
			TiXmlElement *pListOfComps = pMol->FirstChildElement("ListOfComponents");
			if (molId == NULL || pListOfComps == NULL) continue;
			for (TiXmlElement *pComp = pListOfComps->FirstChildElement("Component");
					pComp != NULL; pComp = pComp->NextSiblingElement("Component"))
			{
				const char *id = pComp->Attribute("id");
				if (id != NULL && compId == id) return molId;
			}
		}
	}
	return "";
}


// Follows a reactant molecule through a rule's Map and returns the position,
// among the rule's product patterns, of the one it lands in. Returns -1 if the
// rule deletes the molecule or its Map gives no target, as in XML written by
// old versions of BioNetGen.
static int productPatternOfReactantMolecule(TiXmlElement *pRxnRule, const string &molId)
{
	if (pRxnRule == NULL || molId.empty()) return -1;

	string target;
	TiXmlElement *pMap = pRxnRule->FirstChildElement("Map");
	if (pMap == NULL) return -1;
	for (TiXmlElement *pItem = pMap->FirstChildElement("MapItem");
			pItem != NULL; pItem = pItem->NextSiblingElement("MapItem"))
	{
		const char *source = pItem->Attribute("sourceID");
		const char *targetId = pItem->Attribute("targetID");
		if (source != NULL && targetId != NULL && molId == source) target = targetId;
	}
	if (target.empty()) return -1;

	TiXmlElement *pListOfProductPatterns = pRxnRule->FirstChildElement("ListOfProductPatterns");
	if (pListOfProductPatterns == NULL) return -1;
	int index = 0;
	for (TiXmlElement *pProduct = pListOfProductPatterns->FirstChildElement("ProductPattern");
			pProduct != NULL; pProduct = pProduct->NextSiblingElement("ProductPattern"), ++index)
	{
		TiXmlElement *pListOfMols = pProduct->FirstChildElement("ListOfMolecules");
		if (pListOfMols == NULL) continue;
		for (TiXmlElement *pMol = pListOfMols->FirstChildElement("Molecule");
				pMol != NULL; pMol = pMol->NextSiblingElement("Molecule"))
		{
			const char *id = pMol->Attribute("id");
			if (id != NULL && target == id) return index;
		}
	}
	return -1;
}


// Says how a rule writes the two molecules joined by a bond it deletes: in
// different product patterns ("+" between them), in the same one ("." between
// them, or one molecule bonded to itself), or neither. site1 and site2 are the
// component ids from the rule's DeleteBond operation.
//
// This follows each molecule through the rule's Map to the product pattern it
// lands in. It does not rely on the ensureConnected attribute, which older
// versions of BioNetGen do not write. A molecule the rule deletes has no product
// pattern, and such a bond gets no product-side condition.
static const int PRODUCTS_UNKNOWN = 0;
static const int PRODUCTS_SEPARATE = 1;
static const int PRODUCTS_TOGETHER = 2;
static int deleteBondProductRelation(TiXmlElement *pRxnRule, const string &site1, const string &site2)
{
	int pattern1 = productPatternOfReactantMolecule(pRxnRule, reactantMoleculeOfComponent(pRxnRule, site1));
	int pattern2 = productPatternOfReactantMolecule(pRxnRule, reactantMoleculeOfComponent(pRxnRule, site2));
	if (pattern1 < 0 || pattern2 < 0) return PRODUCTS_UNKNOWN;
	return (pattern1 != pattern2) ? PRODUCTS_SEPARATE : PRODUCTS_TOGETHER;
}


// A rule that deletes a molecule also deletes every bond that molecule holds, so
// the molecules it was holding together are in the same position as the two
// ends of a deleted bond: where the rule writes "+" between them they must end
// up in different complexes, and where it writes "." they must still be in one.
//
// For the molecule a Delete operation removes, this finds each molecule it is
// bonded to in the reactant pattern that the rule keeps, and records it with the
// TransformationSet together with the product pattern it lands in. Deleted
// molecules bonded to one another get the same cluster number, so that what a
// chain of them leaves behind is judged together.
static bool recordSurvivorsOfDeletedMolecule(TiXmlElement *pRxnRule, const string &deletedMolId,
		TransformationSet *ts, map <string,component> &comps)
{
	if (pRxnRule == NULL) return true;

	// every molecule this rule deletes one at a time
	vector <string> deletedMols;
	TiXmlElement *pListOfOperations = pRxnRule->FirstChildElement("ListOfOperations");
	if (pListOfOperations == NULL) return true;
	for (TiXmlElement *pDelete = pListOfOperations->FirstChildElement("Delete");
			pDelete != NULL; pDelete = pDelete->NextSiblingElement("Delete"))
	{
		const char *id = pDelete->Attribute("id");
		const char *keyword = pDelete->Attribute("DeleteMolecules");
		if (id != NULL && keyword != NULL && string(keyword) != "0") deletedMols.push_back(id);
	}

	// the reactant pattern that holds the molecule, and its bonds
	TiXmlElement *pListOfReactantPatterns = pRxnRule->FirstChildElement("ListOfReactantPatterns");
	if (pListOfReactantPatterns == NULL) return true;
	TiXmlElement *pListOfBonds = NULL;
	for (TiXmlElement *pReactant = pListOfReactantPatterns->FirstChildElement("ReactantPattern");
			pReactant != NULL && pListOfBonds == NULL; pReactant = pReactant->NextSiblingElement("ReactantPattern"))
	{
		TiXmlElement *pListOfMols = pReactant->FirstChildElement("ListOfMolecules");
		if (pListOfMols == NULL) continue;
		for (TiXmlElement *pMol = pListOfMols->FirstChildElement("Molecule");
				pMol != NULL; pMol = pMol->NextSiblingElement("Molecule"))
		{
			const char *id = pMol->Attribute("id");
			if (id != NULL && deletedMolId == id) { pListOfBonds = pListOfMols->NextSiblingElement("ListOfBonds"); break; }
		}
	}
	if (pListOfBonds == NULL) return true;

	// each bond as the pair of molecules it joins
	vector <string> bondMol1, bondMol2;
	for (TiXmlElement *pBond = pListOfBonds->FirstChildElement("Bond");
			pBond != NULL; pBond = pBond->NextSiblingElement("Bond"))
	{
		const char *site1 = pBond->Attribute("site1");
		const char *site2 = pBond->Attribute("site2");
		if (site1 == NULL || site2 == NULL) continue;
		bondMol1.push_back(reactantMoleculeOfComponent(pRxnRule, site1));
		bondMol2.push_back(reactantMoleculeOfComponent(pRxnRule, site2));
	}

	// the cluster: this molecule and every deleted molecule reachable from it
	// through bonds between deleted molecules. It is numbered by the position
	// of its first member in the rule's list of deleted molecules.
	vector <string> cluster;
	cluster.push_back(deletedMolId);
	for (unsigned int next = 0; next < cluster.size(); ++next)
	{
		for (unsigned int b = 0; b < bondMol1.size(); ++b)
		{
			string other;
			if (bondMol1[b] == cluster[next]) other = bondMol2[b];
			else if (bondMol2[b] == cluster[next]) other = bondMol1[b];
			else continue;
			if (std::find(deletedMols.begin(), deletedMols.end(), other) == deletedMols.end()) continue;
			if (std::find(cluster.begin(), cluster.end(), other) == cluster.end()) cluster.push_back(other);
		}
	}
	int clusterNumber = (int)deletedMols.size();
	for (unsigned int i = 0; i < deletedMols.size(); ++i)
	{
		if (std::find(cluster.begin(), cluster.end(), deletedMols[i]) != cluster.end()) { clusterNumber = (int)i; break; }
	}

	// each molecule this one holds that the rule keeps
	for (unsigned int b = 0; b < bondMol1.size(); ++b)
	{
		string other;
		if (bondMol1[b] == deletedMolId) other = bondMol2[b];
		else if (bondMol2[b] == deletedMolId) other = bondMol1[b];
		else continue;
		if (other == deletedMolId) continue;
		int productPattern = productPatternOfReactantMolecule(pRxnRule, other);
		if (productPattern < 0) continue;

		map <string,component>::iterator survivor = comps.find(other);
		if (survivor == comps.end()) continue;
		if (!ts->addSurvivorOfDeletedMolecule(survivor->second.t, clusterNumber, productPattern)) return false;
	}
	return true;
}


// Returns false if a rule writes two molecules in one product pattern that it
// can never bring into one complex: they come from different reactant patterns,
// or one of them is created by the rule, and no bond the rule adds joins them,
// directly or through other molecules. "A(s~0) + B(a) -> A(s~1).B(a)" is such a
// rule. BioNetGen generates no reactions for it.
//
// Returns true when the Map gives no targets, as in XML written by old versions
// of BioNetGen, because there is then no telling where a molecule comes from.
static bool productPatternsCanForm(TiXmlElement *pRxnRule)
{
	if (pRxnRule == NULL) return true;
	TiXmlElement *pListOfReactantPatterns = pRxnRule->FirstChildElement("ListOfReactantPatterns");
	TiXmlElement *pListOfProductPatterns = pRxnRule->FirstChildElement("ListOfProductPatterns");
	TiXmlElement *pMap = pRxnRule->FirstChildElement("Map");
	if (pListOfProductPatterns == NULL || pMap == NULL) return true;

	// Every molecule starts in a group: its reactant pattern, or a group of its
	// own if the rule creates it. A component belongs to its molecule's group.
	map <string,string> groupOfReactantMolecule;
	map <string,string> groupOfComponent;
	if (pListOfReactantPatterns != NULL)
	{
		for (TiXmlElement *pReactant = pListOfReactantPatterns->FirstChildElement("ReactantPattern");
				pReactant != NULL; pReactant = pReactant->NextSiblingElement("ReactantPattern"))
		{
			const char *patternId = pReactant->Attribute("id");
			TiXmlElement *pListOfMols = pReactant->FirstChildElement("ListOfMolecules");
			if (patternId == NULL || pListOfMols == NULL) continue;
			for (TiXmlElement *pMol = pListOfMols->FirstChildElement("Molecule");
					pMol != NULL; pMol = pMol->NextSiblingElement("Molecule"))
			{
				const char *molId = pMol->Attribute("id");
				if (molId == NULL) continue;
				groupOfReactantMolecule[molId] = patternId;
				TiXmlElement *pListOfComps = pMol->FirstChildElement("ListOfComponents");
				if (pListOfComps == NULL) continue;
				for (TiXmlElement *pComp = pListOfComps->FirstChildElement("Component");
						pComp != NULL; pComp = pComp->NextSiblingElement("Component"))
				{
					const char *compId = pComp->Attribute("id");
					if (compId != NULL) groupOfComponent[compId] = patternId;
				}
			}
		}
	}

	map <string,string> sourceOfProductMolecule;
	bool mapHasTargets = false;
	for (TiXmlElement *pItem = pMap->FirstChildElement("MapItem");
			pItem != NULL; pItem = pItem->NextSiblingElement("MapItem"))
	{
		const char *source = pItem->Attribute("sourceID");
		const char *target = pItem->Attribute("targetID");
		if (source == NULL || target == NULL) continue;
		mapHasTargets = true;
		sourceOfProductMolecule[target] = source;
	}
	if (!mapHasTargets && !groupOfReactantMolecule.empty()) return true;

	// the group each product molecule starts in, pattern by pattern
	vector < vector <string> > groupsInPattern;
	for (TiXmlElement *pProduct = pListOfProductPatterns->FirstChildElement("ProductPattern");
			pProduct != NULL; pProduct = pProduct->NextSiblingElement("ProductPattern"))
	{
		vector <string> groups;
		TiXmlElement *pListOfMols = pProduct->FirstChildElement("ListOfMolecules");
		if (pListOfMols != NULL)
		{
			for (TiXmlElement *pMol = pListOfMols->FirstChildElement("Molecule");
					pMol != NULL; pMol = pMol->NextSiblingElement("Molecule"))
			{
				const char *molId = pMol->Attribute("id");
				if (molId == NULL) continue;
				string group = molId;   // created by the rule: a group of its own
				map <string,string>::iterator source = sourceOfProductMolecule.find(molId);
				if (source != sourceOfProductMolecule.end())
				{
					map <string,string>::iterator g = groupOfReactantMolecule.find(source->second);
					if (g == groupOfReactantMolecule.end()) continue;   // nothing to go on
					group = g->second;
				}
				groups.push_back(group);
				TiXmlElement *pListOfComps = pMol->FirstChildElement("ListOfComponents");
				if (pListOfComps == NULL) continue;
				for (TiXmlElement *pComp = pListOfComps->FirstChildElement("Component");
						pComp != NULL; pComp = pComp->NextSiblingElement("Component"))
				{
					const char *compId = pComp->Attribute("id");
					if (compId != NULL) groupOfComponent[compId] = group;
				}
			}
		}
		groupsInPattern.push_back(groups);
	}

	// every bond the rule adds merges the groups of the two molecules it joins
	map <string,string> mergedInto;
	TiXmlElement *pListOfOperations = pRxnRule->FirstChildElement("ListOfOperations");
	if (pListOfOperations != NULL)
	{
		for (TiXmlElement *pAddBond = pListOfOperations->FirstChildElement("AddBond");
				pAddBond != NULL; pAddBond = pAddBond->NextSiblingElement("AddBond"))
		{
			const char *site1 = pAddBond->Attribute("site1");
			const char *site2 = pAddBond->Attribute("site2");
			if (site1 == NULL || site2 == NULL) continue;
			map <string,string>::iterator g1 = groupOfComponent.find(site1);
			map <string,string>::iterator g2 = groupOfComponent.find(site2);
			if (g1 == groupOfComponent.end() || g2 == groupOfComponent.end()) continue;
			string root1 = g1->second, root2 = g2->second;
			while (mergedInto.find(root1) != mergedInto.end()) root1 = mergedInto[root1];
			while (mergedInto.find(root2) != mergedInto.end()) root2 = mergedInto[root2];
			if (root1 != root2) mergedInto[root2] = root1;
		}
	}

	// the molecules of one product pattern must all be in one merged group
	for (unsigned int p = 0; p < groupsInPattern.size(); ++p)
	{
		string first;
		for (unsigned int m = 0; m < groupsInPattern[p].size(); ++m)
		{
			string root = groupsInPattern[p][m];
			while (mergedInto.find(root) != mergedInto.end()) root = mergedInto[root];
			if (m == 0) first = root;
			else if (root != first) return false;
		}
	}
	return true;
}


// The root of x in a union-find kept as a map from each element to its parent.
static string unionFindRoot(map <string,string> &parent, const string &x)
{
	string root = x;
	while (parent[root] != root) root = parent[root];
	return root;
}


// For a rule with several product patterns, places molecules of its reactant
// patterns in its product patterns (TransformationSet::addProductPlacement), so
// that checkMolecularity() can require "+" between every two product patterns
// and "." within each.
//
// A product pattern is cut into parts: the molecules its bonds hold together
// without going through a molecule the rule creates. A part's molecules are
// bonded to one another once the rule has fired, so one molecule placed for
// each part stands for the whole part. Parts joined through created molecules
// share a group, which the check takes as held together.
//
// A part that is a whole reactant pattern the rule leaves alone (it deletes and
// adds no bond there and deletes no molecule) gets no placement: that complex
// is not changed, and the molecularity checks keep it apart from the other
// reactants' complexes. Nor does a part with no molecule the rule maps. A
// mapping added for one would change how the rule counts its matches: a
// molecule joined to the rest of the reactant pattern by "." alone, such as C
// in A(b!1).B(a!1).C(), would make each C in the complex a match of its own.
//
// Places nothing when the Map gives no targets, as in XML written by old
// versions of BioNetGen; the checks then fall back on the bonds the rule deletes.
static bool placeProductPatterns(TiXmlElement *pRxnRule, map <string,TemplateMolecule *> &reactantTemplates,
		TransformationSet *ts)
{
	if (pRxnRule == NULL || ts->getNumProductPatterns() < 2) return true;
	TiXmlElement *pListOfReactantPatterns = pRxnRule->FirstChildElement("ListOfReactantPatterns");
	TiXmlElement *pListOfProductPatterns = pRxnRule->FirstChildElement("ListOfProductPatterns");
	TiXmlElement *pMap = pRxnRule->FirstChildElement("Map");
	if (pListOfReactantPatterns == NULL || pListOfProductPatterns == NULL || pMap == NULL) return true;

	// the reactant pattern of each reactant molecule, and of each component
	map <string,int> reactantPatternOfMolecule;
	map <string,string> moleculeOfReactantComponent;
	vector < vector <string> > moleculesOfReactantPattern;
	for (TiXmlElement *pReactant = pListOfReactantPatterns->FirstChildElement("ReactantPattern");
			pReactant != NULL; pReactant = pReactant->NextSiblingElement("ReactantPattern"))
	{
		vector <string> molecules;
		TiXmlElement *pListOfMols = pReactant->FirstChildElement("ListOfMolecules");
		for (TiXmlElement *pMol = pListOfMols ? pListOfMols->FirstChildElement("Molecule") : NULL;
				pMol != NULL; pMol = pMol->NextSiblingElement("Molecule"))
		{
			const char *molId = pMol->Attribute("id");
			if (molId == NULL) continue;
			reactantPatternOfMolecule[molId] = (int)moleculesOfReactantPattern.size();
			molecules.push_back(molId);
			TiXmlElement *pListOfComps = pMol->FirstChildElement("ListOfComponents");
			for (TiXmlElement *pComp = pListOfComps ? pListOfComps->FirstChildElement("Component") : NULL;
					pComp != NULL; pComp = pComp->NextSiblingElement("Component"))
			{
				const char *compId = pComp->Attribute("id");
				if (compId != NULL) moleculeOfReactantComponent[compId] = molId;
			}
		}
		moleculesOfReactantPattern.push_back(molecules);
	}

	// the reactant molecule each product molecule comes from
	map <string,string> sourceOfProductMolecule;
	for (TiXmlElement *pItem = pMap->FirstChildElement("MapItem");
			pItem != NULL; pItem = pItem->NextSiblingElement("MapItem"))
	{
		const char *source = pItem->Attribute("sourceID");
		const char *target = pItem->Attribute("targetID");
		if (source == NULL || target == NULL) continue;
		if (reactantPatternOfMolecule.find(source) == reactantPatternOfMolecule.end()) continue;
		sourceOfProductMolecule[target] = source;
	}
	if (sourceOfProductMolecule.empty()) return true;

	// product molecules in order, the pattern of each, and the parts and groups
	// their bonds make
	vector <string> productMolecules;
	map <string,int> patternOfProductMolecule;
	map <string,string> moleculeOfProductComponent;
	map <string,string> partParent, groupParent;
	int patternIndex = 0;
	for (TiXmlElement *pProduct = pListOfProductPatterns->FirstChildElement("ProductPattern");
			pProduct != NULL; pProduct = pProduct->NextSiblingElement("ProductPattern"), ++patternIndex)
	{
		TiXmlElement *pListOfMols = pProduct->FirstChildElement("ListOfMolecules");
		for (TiXmlElement *pMol = pListOfMols ? pListOfMols->FirstChildElement("Molecule") : NULL;
				pMol != NULL; pMol = pMol->NextSiblingElement("Molecule"))
		{
			const char *molId = pMol->Attribute("id");
			if (molId == NULL) continue;
			productMolecules.push_back(molId);
			patternOfProductMolecule[molId] = patternIndex;
			partParent[molId] = molId;
			groupParent[molId] = molId;
			TiXmlElement *pListOfComps = pMol->FirstChildElement("ListOfComponents");
			for (TiXmlElement *pComp = pListOfComps ? pListOfComps->FirstChildElement("Component") : NULL;
					pComp != NULL; pComp = pComp->NextSiblingElement("Component"))
			{
				const char *compId = pComp->Attribute("id");
				if (compId != NULL) moleculeOfProductComponent[compId] = molId;
			}
		}
		TiXmlElement *pListOfBonds = pProduct->FirstChildElement("ListOfBonds");
		for (TiXmlElement *pBond = pListOfBonds ? pListOfBonds->FirstChildElement("Bond") : NULL;
				pBond != NULL; pBond = pBond->NextSiblingElement("Bond"))
		{
			const char *site1 = pBond->Attribute("site1");
			const char *site2 = pBond->Attribute("site2");
			if (site1 == NULL || site2 == NULL) continue;
			map <string,string>::iterator m1 = moleculeOfProductComponent.find(site1);
			map <string,string>::iterator m2 = moleculeOfProductComponent.find(site2);
			if (m1 == moleculeOfProductComponent.end() || m2 == moleculeOfProductComponent.end()) continue;
			string g1 = unionFindRoot(groupParent, m1->second), g2 = unionFindRoot(groupParent, m2->second);
			if (g1 != g2) groupParent[g2] = g1;
			if (sourceOfProductMolecule.count(m1->second) && sourceOfProductMolecule.count(m2->second))
			{
				string p1 = unionFindRoot(partParent, m1->second), p2 = unionFindRoot(partParent, m2->second);
				if (p1 != p2) partParent[p2] = p1;
			}
		}
	}

	// the reactant patterns in which the rule deletes or adds a bond or deletes
	// a molecule
	set <int> touched;
	TiXmlElement *pListOfOperations = pRxnRule->FirstChildElement("ListOfOperations");
	for (TiXmlElement *pOp = pListOfOperations ? pListOfOperations->FirstChildElement() : NULL;
			pOp != NULL; pOp = pOp->NextSiblingElement())
	{
		string op = pOp->Value();
		if (op == "DeleteBond" || op == "AddBond")
		{
			const char *sites[2] = { pOp->Attribute("site1"), pOp->Attribute("site2") };
			for (int k = 0; k < 2; ++k)
			{
				if (sites[k] == NULL) continue;
				map <string,string>::iterator m = moleculeOfReactantComponent.find(sites[k]);
				if (m != moleculeOfReactantComponent.end()) touched.insert(reactantPatternOfMolecule[m->second]);
			}
		}
		else if (op == "Delete")
		{
			const char *id = pOp->Attribute("id");
			if (id == NULL) continue;
			map <string,int>::iterator r = reactantPatternOfMolecule.find(id);
			if (r != reactantPatternOfMolecule.end()) touched.insert(r->second);
		}
	}

	// one placement for each part, in the order of the product molecules
	map <string,int> groupNumber;
	set <string> partsDone;
	for (unsigned int m = 0; m < productMolecules.size(); ++m)
	{
		if (!sourceOfProductMolecule.count(productMolecules[m])) continue;
		string part = unionFindRoot(partParent, productMolecules[m]);
		if (!partsDone.insert(part).second) continue;

		// the reactant molecules in this part, and their reactant patterns
		vector <string> members;
		set <int> memberPatterns;
		for (unsigned int k = m; k < productMolecules.size(); ++k)
		{
			if (!sourceOfProductMolecule.count(productMolecules[k])) continue;
			if (unionFindRoot(partParent, productMolecules[k]) != part) continue;
			string source = sourceOfProductMolecule[productMolecules[k]];
			members.push_back(source);
			memberPatterns.insert(reactantPatternOfMolecule[source]);
		}
		if (memberPatterns.size() == 1)
		{
			int r = *memberPatterns.begin();
			if (!touched.count(r) && members.size() == moleculesOfReactantPattern[r].size()) continue;
		}

		// a molecule of the part that the rule already maps
		TemplateMolecule *placedTemplate = NULL;
		for (unsigned int k = 0; k < members.size() && placedTemplate == NULL; ++k)
		{
			map <string,TemplateMolecule *>::iterator t = reactantTemplates.find(members[k]);
			if (t == reactantTemplates.end() || t->second->getMoleculeType()->isPopulationType()) continue;
			if (t->second->getN_mapGenerators() > 0) placedTemplate = t->second;
		}
		if (placedTemplate == NULL) continue;

		string group = unionFindRoot(groupParent, productMolecules[m]);
		if (!groupNumber.count(group))
		{
			int next = (int)groupNumber.size();
			groupNumber[group] = next;
		}
		if (!ts->addProductPlacement(placedTemplate, patternOfProductMolecule[productMolecules[m]], groupNumber[group]))
			return false;
	}
	return true;
}


namespace {

// A composite rate law that reads reactant_N() reads the count of the rule's
// Nth reactant. A rule with fewer than N reactants has no such count: the
// function was evaluated with the counts it had, reading past them, and a
// zero-order rule, which has none, crashed the run.
bool refuseReactantCountBeyondRule(System *s, const string &rxnName, const string &functionName,
		TransformationSet *ts)
{
	CompositeFunction *cf = s->getCompositeFunctionByName(functionName);
	if (cf == NULL || cf->getNumOfReactantCounts() <= (int)ts->getNreactants()) return false;
	cerr << "Error!! The rate law of ReactionRule " << rxnName << " uses function '"
	     << functionName << "', which reads reactant_" << cf->getNumOfReactantCounts()
	     << "(), but the rule has " << ts->getNreactants() << " reactant(s)." << endl;
	return true;
}

// RuleWorld/nfsim#112: NFsim draws each waiting time from the rates at the
// last event and keeps it until the event fires.  A rate that reads time()
// would only be re-read when some reaction fires, so a rate that starts at
// zero never fires and a switch takes effect late.  Until waiting times are
// drawn against a time-varying rate, refuse such a rate law at load.
bool refuseTimeDependentRateLaw(System *s, const string &rxnName, const string &functionName)
{
	if (!s->functionReadsTime(functionName)) return false;
	cerr << "Error!! The rate law of ReactionRule " << rxnName << " uses function '"
	     << functionName << "', which reads time()." << endl;
	cerr << "  NFsim does not yet follow a rate as time() changes it between events, so the" << endl;
	cerr << "  results would be wrong (RuleWorld/nfsim#112).  A function that reads time()" << endl;
	cerr << "  can still be output with -ogf." << endl;
	return true;
}

// A rate law with arguments is evaluated for each reactant, and the value is
// kept until that reactant changes, so it would not follow a table of time
// between those changes (#142).  A rate law without arguments is read again
// at each of the table's breakpoints (System::advanceTimeTables).
bool refuseLocalTimeTableRateLaw(System *s, const string &rxnName, const string &functionName)
{
	if (!s->functionReadsTimeTable(functionName)) return false;
	cerr << "Error!! The rate law of ReactionRule " << rxnName << " uses function '"
	     << functionName << "', which takes arguments and reads a table function of time." << endl;
	cerr << "  NFsim keeps such a rate for each reactant until that reactant changes, so it" << endl;
	cerr << "  would not follow the table, and the results would be wrong (#142).  A rate" << endl;
	cerr << "  law without arguments can read the table." << endl;
	return true;
}

} // namespace

System * NFinput::initializeFromXML(
		string filename,
		bool blockSameComplexBinding,
		int globalMoleculeLimit,
		bool verbose,
		int &suggestedTraversalLimit,
		bool evaluateComplexScopedLocalFunctions,
		bool connectivityFlag,
		const set<string> &changeableParameters)
{
	if(!verbose) cout<<"reading xml file ("+filename+")  \n\t[";
	if(verbose) cout<<"\tTrying to read xml model specification file: \t\n'"<<filename<<"'"<<endl;


	TiXmlDocument doc(filename.c_str());
	bool loadOkay = doc.LoadFile();
	if (loadOkay)
	{
		if(verbose) cout<<"\t\tread was successful... beginning parse..."<<endl<<endl;

		//First declare our system
		System *s;

		//Read in the root node, which should give us the system's name
		TiXmlHandle hDoc(&doc);
		TiXmlElement *pModel = hDoc.FirstChildElement().Node()->FirstChildElement("model");
		if(!pModel) { cout<<"\tNo 'model' tag found.  Quitting."; return NULL; }

		// Decide whether the System must track complexes (useComplex). Four
		// independent needs require it:
		//   1. the caller's molecularity policy (on unless -no-bscb is given):
		//      the same-complex binding / molecularity checks need membership.
		//   2. any Species-typed observable: those are counted by iterating
		//      complexes, and their incremental count is only correct if complex
		//      tracking is on from System construction (before molecules and
		//      observables are built). Species observables can therefore require
		//      complex tracking even when the molecularity checks are turned off.
		//   3. a stoichiometric Molecules observable or a disjoint pattern, for
		//      which the reader asks for complex tracking as it loads. That too
		//      has to be on from System construction.
		//   4. bngsim: a reactant a rule does not transform, which ReactionClass
		//      counts once per complex only while complexes are tracked
		//      (modelHasPureContextReactant()).
		// The CLI passes true through this parameter unless -no-bscb is given, so
		// the same effective policy controls both System tracking and
		// TransformationSet molecularity checks.
		bool useComplex = blockSameComplexBinding || modelHasSpeciesObservable(pModel)
				|| modelNeedsComplexBookkeepingForPatterns(pModel)
				|| modelHasPureContextReactant(pModel);

		//Make sure the basics are there
		string modelName;
		if(!pModel->Attribute("id"))  {
			s=new System("nameless",useComplex,globalMoleculeLimit);
			if(verbose) cout<<"\tNo System name given, so I'm calling your system: "<<s->getName()<<endl;
		}
		else  {
			modelName=pModel->Attribute("id");
			s=new System(modelName,useComplex,globalMoleculeLimit);
			if(verbose) cout<<"\tCreating system: "<<s->getName()<<endl;
		}

		if (pModel->Attribute("NumberPerQuantityUnit")) {
			double npqu = NFutil::convertToDouble(pModel->Attribute("NumberPerQuantityUnit"));
			s->setNumberPerQuantityUnit(npqu);
			if (verbose) cout << "\tNumberPerQuantityUnit = " << npqu << endl;
		}

		// set evaluation of complex-scoped local functions (true or false)
		s->setEvaluateComplexScopedLocalFunctions(evaluateComplexScopedLocalFunctions);


		// set inferring and using reaction connectivity flag
		s->useConnectivityFlag(connectivityFlag);

		// the parameters the caller may change after load, which decide
		// whether a rule whose rate is zero at load is kept
		s->setChangeableParameters(changeableParameters);

		// Read the key lists needed for the simulation and make sure they exist...
		TiXmlElement *pListOfParameters = pModel->FirstChildElement("ListOfParameters");
		if(!pListOfParameters) { cout<<"\tNo 'ListOfParameters' tag found.  Quitting."; delete s; return NULL; }
		TiXmlElement *pListOfFunctions = pModel->FirstChildElement("ListOfFunctions");
		TiXmlElement *pListOfMoleculeTypes = pListOfParameters->NextSiblingElement("ListOfMoleculeTypes");
		if(!pListOfMoleculeTypes) { cout<<"\tNo 'ListOfMoleculeTypes' tag found.  Quitting."; delete s; return NULL; }
		TiXmlElement *pListOfCompartments = pModel->FirstChildElement("ListOfCompartments");
		TiXmlElement *pListOfSpecies = pListOfMoleculeTypes->NextSiblingElement("ListOfSpecies");
		if(!pListOfSpecies) { cout<<"\tNo 'ListOfSpecies' tag found.  Quitting."; delete s; return NULL; }
		TiXmlElement *pListOfReactionRules = pListOfSpecies->NextSiblingElement("ListOfReactionRules");
		if(!pListOfReactionRules) { cout<<"\tNo 'ListOfReactionRules' tag found.  Quitting."; delete s; return NULL; }
		TiXmlElement *pListOfObservables = pListOfReactionRules->NextSiblingElement("ListOfObservables");
		if(!pListOfObservables) { cout<<"\tNo 'ListOfObservables' tag found.  Quitting."; delete s; return NULL; }


		//Now retrieve the parameters first so compartments can resolve
		//sizeParameter references (#105), and save the parameters in a map.
		if(!verbose) cout<<"-";
		else cout<<"\n\tReading parameter list..."<<endl;
		map<string, double> parameter;
		if(!initParameters(pListOfParameters, s, parameter, verbose))
		{
			cout<<"\n\nI failed at parsing your Parameters.  Check standard error for a report."<<endl;
			if(s!=NULL) delete s;
			return NULL;
		}

		// Parse compartments after parameters so sizeParameter resolves (#105).
		if (pListOfCompartments) {
			if (!initCompartments(pListOfCompartments, s, verbose)) {
				cout << "\n\nI failed at parsing your Compartments. Quitting." << endl;
				if (s != NULL) delete s;
				return NULL;
			}
		}

		if(!verbose) cout<<"-";
		else cout<<"\n\tReading list of MoleculeTypes..."<<endl;
		map<string,int> allowedStates;
		if(!initMoleculeTypes(pListOfMoleculeTypes, s, allowedStates, verbose))
		{
			cout<<"\n\nI failed at parsing your MoleculeTypes.  Check standard error for a report."<<endl;
			if(s!=NULL) delete s;
			return NULL;
		}


		if(!verbose) cout<<"-";
		else cout<<"\n\tReading list of Species..."<<endl;
		// AS2023 - initialize log string, get the starting species
		string logstr="";
		logstr = initStartSpecies(pListOfSpecies, s, parameter, allowedStates, verbose);
		// AS2023 - an empty log is a failed initStartSpecies call now
		if(logstr.empty())
		{
			cout<<"\n\nI failed at parsing your species.  Check standard error for a report."<<endl;
			if(s!=NULL) delete s;
			return NULL;
		}
		// AS2023 - store the species log for later writing
		s->setSpeciesLog(logstr);

		if(!verbose) cout<<"-";
		else cout<<"\n\tReading list of Observables..."<<endl;
		if(!initObservables(pListOfObservables, s, parameter, allowedStates, verbose, suggestedTraversalLimit))
		{
			cout<<"\n\nI failed at parsing your observables.  Check standard error for a report."<<endl;
			if(s!=NULL) delete s;
			return NULL;
		}



		if(!verbose) cout<<"-";
		else if(pListOfFunctions) cout<<"\n\tReading list of Functions..."<<endl;
		if(pListOfFunctions)
		{
			if(!initFunctions(pListOfFunctions, s, parameter, pListOfObservables,allowedStates,verbose)) {
				cout<<"\n\nI failed at parsing your Global Functions.  Check standard error for a report."<<endl;
				if(s!=NULL) delete s;
				return NULL;
			}
		}



		//We have to read reactionRules AFTER observables because sometimes reactions
		//might depend on some observable...
		if(!verbose) cout<<"-";
		else cout<<"\n\tReading list of Reaction Rules..."<<endl;

		// Parse energy patterns for eBNGL support (must come before reaction rules)
		if (!NFinput::parseEnergyPatterns(pModel, s, parameter, verbose)) {
			cerr << "Error parsing energy patterns. Quitting." << endl;
			delete s;
			return NULL;
		}

		if(!initReactionRules(pListOfReactionRules, s, parameter, allowedStates, blockSameComplexBinding, verbose, suggestedTraversalLimit))
		{
			cout<<"\n\nI failed at parsing your reaction rules.  Check standard error for a report."<<endl;
			if(s!=NULL) delete s;
			return NULL;
		}

		/////////////////////////////////////////
		// Parse is finally over!  Now we just have to take care of some final details.

		//Finish up the output message
		if(!verbose) cout<<"-]\n";

		//We no longer prepare the simulation here!  You have to do it yourself

		return s;
	}
	else
	{
		cout<<"\nError reading the file.  I could not find / open it, or it is not valid xml."<<endl;
	}


	return 0;
}




bool NFinput::initCompartments(TiXmlElement *pListOfCompartments, System *s, bool verbose)
{
	if (!pListOfCompartments) return true;
	if (verbose) cout << "\n\tReading compartment list..." << endl;

	TiXmlElement *pCompElement;
	map<string, string> parentMap;

	for (pCompElement = pListOfCompartments->FirstChildElement();
		 pCompElement != 0; pCompElement = pCompElement->NextSiblingElement())
	{
		string tagName = pCompElement->Value();
		if (tagName != "compartment" && tagName != "Compartment") continue;

		if (!pCompElement->Attribute("id")) {
			cerr << "\t\t!!A Compartment is missing the 'id' attribute! Quitting." << endl;
			return false;
		}
		string id = pCompElement->Attribute("id");

		// Get other attributes
		int spatialDimensions = 3;
		if (pCompElement->Attribute("spatialDimensions"))
			spatialDimensions = NFutil::convertToInt(pCompElement->Attribute("spatialDimensions"));
		else if (pCompElement->Attribute("dimension"))
			spatialDimensions = NFutil::convertToInt(pCompElement->Attribute("dimension"));

		double size = 1.0;
		if (pCompElement->Attribute("size"))
			size = NFutil::convertToDouble(pCompElement->Attribute("size"));

		Compartment *c = new Compartment(id, spatialDimensions, size);
		s->addCompartment(c);
		if (pCompElement->Attribute("sizeParameter") &&
			!s->setCompartmentSizeParameter(id, pCompElement->Attribute("sizeParameter"))) {
			cerr << "Compartment '" << id << "' refers to unknown size parameter '"
			     << pCompElement->Attribute("sizeParameter") << "'." << endl;
			return false;
		}

		// Record outside compartment for second pass
		if (pCompElement->Attribute("outside")) {
			parentMap[id] = pCompElement->Attribute("outside");
		}
	}

	// Second pass to set parent (outside) pointers
	map<string, string>::iterator it;
	for (it = parentMap.begin(); it != parentMap.end(); ++it) {
		Compartment *child = s->getCompartment(it->first);
		Compartment *parent = s->getCompartment(it->second);
		if (child && parent) {
			child->setParent(parent);
		} else if (child) {
			cerr << "\t\t!!Warning: Compartment '" << it->first << "' refers to unknown outside compartment '" << it->second << "'." << endl;
		}
	}

	return true;
}


bool NFinput::initParameters(TiXmlElement *pListOfParameters, System *s, map <string,double> &parameter, bool verbose)
{
	try {
		//Loop through all the parameter elements
		TiXmlElement *pParamElement;
		for ( pParamElement = pListOfParameters->FirstChildElement("Parameter");
				pParamElement != 0; pParamElement = pParamElement->NextSiblingElement("Parameter"))
		{

			//Try to extract out the parameter name
			string paramName;
			if(!pParamElement->Attribute("id")) {
				cerr<<"\t\t!!A Parameter is undefined! It is missing the 'id' attribute!  Quitting.\n";
				return false;
			} else {
				paramName = pParamElement->Attribute("id");
			}

			//Try to parse the value of the parameter
			string paramValue;
			if(!pParamElement->Attribute("value")) {
				cerr<<"\t\t!!A Parameter '"<<paramName<<"' does not have the 'value' attribute defined! Quitting.\n";
				return false;
			} else {
				paramValue = pParamElement->Attribute("value");
			}

			//See if we can get the parameter value into a double
			double d = 0;
			try {
				d = NFutil::convertToDouble(paramValue);
			} catch (std::runtime_error e) {
				cerr<<"I couldn't understand your parameter: "<<paramName<<endl;
				cerr<<e.what()<<endl;
				return false;
			}

			// Make sure we haven't tried to add this parameter before
			if(parameter.find(paramName)!=parameter.end()) {
				cerr<<"You tried to define the parameter '"+paramName+"' more than once.  I think"<<endl;
				cerr<<"you made a mistake.  I'll forgive you, but I'm quitting now."<<endl;
				return false;
			}

			//Save the parameter into our parameter map
			parameter[paramName]=d;
			s->addParameter(paramName,d);
			if(verbose) cout<<"\t\t Identified parameter:\t"<<paramName<<"\tValue:"<<d<<endl;
		}
		return true;
	} catch (...) {
		cerr<<"Undefined exception thrown while parsing the parameters."<<endl;
		return false;
	}
	return false;
}













/**
 *
 * The strategy is to look at one MoleculeType at a time, make sure that moleculeType contains
 * valid information, then, and only then, create it.
 *
 *
 */
bool NFinput::initMoleculeTypes(
		TiXmlElement * pListOfMoleculeTypes,
		System * s,
		map<string,int> &allowedStates,
		bool verbose)
{
	try {
		vector <string> compLabels;
		vector <string> defaultCompState;
		vector <vector <string> > possibleComponentStates;
		vector <vector <string> > identicalComponents;
		vector <bool> isIntegerComponent;
		//Organized as each vector in this vector contains the set of names of components that are identical

		vector <int> firstSymSiteToAppend;  //If we find a symmetric component, we should go
		                                    //back and name append a '1' to the name.

		//Loop through the MoleculeType tags...
		TiXmlElement *pMoTypeEl;
		for ( pMoTypeEl = pListOfMoleculeTypes->FirstChildElement("MoleculeType"); pMoTypeEl != 0; pMoTypeEl = pMoTypeEl->NextSiblingElement("MoleculeType"))
		{
			//Check if MoleculeType tag has a name...
			if(!pMoTypeEl->Attribute("id")) {
				cerr<<"!!!Error:  MoleculeType tag must contain the id attribute.  Quitting."<<endl;
				return false;
			}

			//Read in the MoleculeType Name
			string typeName = pMoTypeEl->Attribute("id");

			//Make sure the name isn't null & output a message if needed
			string lowerCaseTypeName = "";
			lowerCaseTypeName.reserve(typeName.size());
			std::transform(typeName.begin(),typeName.end(),lowerCaseTypeName.begin(),::tolower);
			if(typeName.compare("null")==0 || typeName.compare("trash")==0){
				if(verbose) cout<<"\t\tSkipping Moleculetype of name: '" + typeName + "'"<<endl;
				continue;
			}
			if(verbose) cout<<"\t\tReading and Creating MoleculeType: "+typeName+"(";


			//Check for population flag  --justin
			bool isPopulation = false;
			if ( pMoTypeEl->Attribute("population") )
			{
				string popFlag = pMoTypeEl->Attribute("population");
				if( popFlag.compare("1") == 0 )
				{
					isPopulation = true;
					if(verbose) cout << "\t\tTreating molecule type '" << typeName << "' as a population" << endl;
				}
			}

			//Get the list of components in the moleculeType
			TiXmlElement *pListOfComp = pMoTypeEl->FirstChildElement("ListOfComponentTypes");
			if(pListOfComp)
			{
				if ( isPopulation )
				{   // Populations aren't allowed to have components!  --Justin
					cerr<<"!!!Error:  Population type " << typeName << " is not allowed to have components! Quitting." << endl;
					return false;
				}

				//Loop through the list of components
				TiXmlElement *pComp;
				for ( pComp = pListOfComp->FirstChildElement("ComponentType"); pComp != 0; pComp = pComp->NextSiblingElement("ComponentType"))
				{
					//Check again for errors by making sure the component has a name
					if(!pComp->Attribute("id")) {
						if(verbose) cout<<" ?? ...\n";
						cerr<<"!!!Error:  ComponentType tag in MoleculeType: '" + typeName + "' must contain the id attribute.  Quitting."<<endl;
						return false;
					}

					//Read in the component name and output its value
					string compName = pComp->Attribute("id");
					if(verbose) {
						if(compLabels.size()!=0) cout<<","+compName; else cout<<compName;
					}

					//First check if the component Name already exists, if so, we gotta do more!
					//This means that one of the sites are symmetric, so we must handle it correctly
					int pos=0;
					for(vector<string>::iterator it = compLabels.begin(); it != compLabels.end(); ++it,++pos ) {

						if((*it)==compName) {
							bool shouldAdd = true;
							for(unsigned int k=0; k<firstSymSiteToAppend.size(); k++) {
								if(firstSymSiteToAppend.at(k)==pos) { shouldAdd=false; break; }
							}
							if(shouldAdd) firstSymSiteToAppend.push_back(pos);


							string newCompName = compName;
							string num="0"; bool matchedSiteName=false;
							unsigned int identCompSize = identicalComponents.size();
							for(unsigned int is=0; is<identCompSize; is++)
							{
								if(identicalComponents.at(is).at(0)==(compName+"1"))
								{
									unsigned int lastIndex = identicalComponents.at(is).size();
									std::stringstream lastIndexStream; lastIndexStream << lastIndex+1;
									num = lastIndexStream.str();
									newCompName = compName+num;
									identicalComponents.at(is).push_back(newCompName);
									matchedSiteName = true;
								}
							}
							if(!matchedSiteName) {  // We have to handle the first matched site differently
								num="2";
								newCompName = compName+num;
								vector <string> v;
								v.push_back(compName+"1");
								v.push_back(newCompName);
								identicalComponents.push_back(v);
							}
							compName = newCompName;
							break;
						}
					}


					compLabels.push_back(compName);

					bool isIntegerState=false;

					//Take a look at the list of allowed states - this is where we determine if the component
					//site should be an integer state or a string
					vector <string> possibleStateNames;
					TiXmlElement *pListOfAllowedStates = pComp->FirstChildElement("ListOfAllowedStates");
					if(pListOfAllowedStates)
					{

						// First, loop through all the allowed states to determine if we need to parse this as an
						// integer site or a string site, by counting up the number of sting or integer sites
						int stringComponentNameCount = 0;
						int intComponentNameCount = 0;  int maxStateValue = -1;
						bool throwStateValLessThanZeroError = false;
						int plusMinusComponentNameCount = 0;

						TiXmlElement *pAlStates=0;
						for ( pAlStates = pListOfAllowedStates->FirstChildElement("AllowedState"); pAlStates != 0; pAlStates = pAlStates->NextSiblingElement("AllowedState"))
						{
							if(!pAlStates->Attribute("id")) {
								cerr<<"!!!Error:  AllowedState tag in ComponentType '"+compName+"' of MoleculeType: '" +
									typeName + "' must contain the id attribute.  Quitting."<<endl;
								return false;
							}

							string aState = pAlStates->Attribute("id");
							try {
								int stateVal= NFutil::convertToInt(aState);
								//Also check now to make sure that stateVal is nonnegative - we don't allow that because
								//of the way states are indexed
								if(stateVal<0) { throwStateValLessThanZeroError = true; }
								if(stateVal>maxStateValue) { maxStateValue = stateVal; }
								intComponentNameCount++;
							} catch (std::runtime_error e) {
								//If we catch an error, than the state value was a string (not an integer) and
								//we should handle as such.
								if(aState!="PLUS" && aState!="MINUS") {
									stringComponentNameCount++;
								}
								else {
									plusMinusComponentNameCount++;
								}
							}
						}


						// If we should parse the states as strings...
						if(stringComponentNameCount>0) {
							if(plusMinusComponentNameCount>0) {
								cerr<<"Warning!! when creating Component '"+compName+"' of MoleculeType: '"+
									typeName +"'.\n  State values are being parsed as a string, and you " +
									"have included 'PLUS' or 'MINUS' as state labels.  In this context, " +
									"'PLUS' and 'MINUS' do NOT increment or decrement the state values.\n" +
									"If you want to increment or decrement an integer state, there can be no " +
									"strings used as component names!  All state values must be integers.  So be careful!" <<endl;
							}

							int allowedStateCount = 0;
							for ( pAlStates = pListOfAllowedStates->FirstChildElement("AllowedState"); pAlStates != 0; pAlStates = pAlStates->NextSiblingElement("AllowedState"))
							{
								string aState = pAlStates->Attribute("id");
								if(allowedStates.find(typeName+"_"+compName+"_"+aState)!=allowedStates.end()) continue;
								allowedStates[typeName+"_"+compName+"_"+aState] = allowedStateCount;
								allowedStateCount++;
								possibleStateNames.push_back(aState);
								if(verbose) cout<<"~"<<aState;
							}
							isIntegerState = false;
						}

						// If we should parse as integer states
						else if (intComponentNameCount>0 && stringComponentNameCount==0) {

							//First make sure that all the state values were greater than zero
							if(throwStateValLessThanZeroError || maxStateValue<0) {
								cerr<<"Error when creating Component '"+compName+"' of MoleculeType: '"+
									typeName +"'.\n  State values cannot be negative Integers!" +
									" Check your moleculeTypes."<<endl;
								return false;
							}
							//Second, check that the max state value was less than the limit
							if(maxStateValue>10000) {
								cerr<<"Error when creating Component '"+compName+"' of MoleculeType: '"+
									typeName +"'.\n  State values that are Integers cannot exceed" +
									" a value of 10,000!  Recheck your moleculeTypes."<<endl;
								return false;
							}

							//Finally, we have the max value of our integers, and we know that they are correct!  So
							//Let's build the list of possible state Integer values, and get the heck out of this
							//annoying loop.
							string stateString=""; int allowedStateCount = 0;
							for(int sv = 0; sv<=maxStateValue; sv++) {
								stringstream out; out << sv;
								string stateString = out.str();
								allowedStates[typeName+"_"+compName+"_"+stateString] = sv;
								allowedStateCount++;
								possibleStateNames.push_back(stateString);
							}
							if(verbose) cout<<"~integer[0-"<<maxStateValue<<"]";

							//Now we remember that this is an integer state, and break because we have already
							//created all possible state values for this component
							isIntegerState=true;
						}

						else { /* no possible states... */ }


					}

					//register if the component has an integer state, if so, remember that
					if(isIntegerState) isIntegerComponent.push_back(true);
					else isIntegerComponent.push_back(false);

					//register the possible component states and names, with the default set
					//at the first allowed state given, or "" if no allowed states are provided
					possibleComponentStates.push_back(possibleStateNames);
					if(possibleStateNames.size()>=1) defaultCompState.push_back(possibleStateNames.at(0));
					else defaultCompState.push_back("");
				}
			}
			if(verbose) cout<<")"<<endl;
			if(verbose) {
				// Optimization: Cache size of identicalComponents to avoid repeatedly calling .size()
				// This avoids re-evaluating the size for the loop condition, preventing unnecessary overhead
				unsigned int identicalComponentsSize = identicalComponents.size();
				for(unsigned int is=0; is<identicalComponentsSize; is++)  {
					cout<<"\t\t\t-Identified Equivalent Components: ";
					// Optimization: Cache size of each component vector to avoid calling .size() within the nested loop
					// This improves performance and is a standard C++ optimization practice
					unsigned int componentVecSize = identicalComponents.at(is).size();
					for(unsigned int isvec=0; isvec<componentVecSize; isvec++) {
						cout<<identicalComponents.at(is).at(isvec)<<" ";
					} cout<<endl;
				}
			}



			//Go back and set the first symmetric component label to be 'compName1' so we know
			//immediately that they are symmetric sites (have to add in the possible binding site
			//names as well!
			// Optimization: Cache size of firstSymSiteToAppend to avoid calling .size() within the loop
			unsigned int firstSymSiteToAppendSize = firstSymSiteToAppend.size();
			for(unsigned int k=0; k<firstSymSiteToAppendSize; k++) {
				string originalCompLabel = compLabels.at(firstSymSiteToAppend.at(k));
				compLabels.at(firstSymSiteToAppend.at(k)) = compLabels.at(firstSymSiteToAppend.at(k))+"1";

				string oldKeyStart = typeName+"_"+originalCompLabel+"_";
				map<string,int>::iterator it;
				for ( it=allowedStates.begin() ; it != allowedStates.end(); it++ ) {
					string mappedKey = (*it).first;
					if(mappedKey.size()<=oldKeyStart.size()) continue;

					if(mappedKey.substr(0,oldKeyStart.size())==oldKeyStart) {
						allowedStates[typeName+"_"+originalCompLabel+"1_"+mappedKey.substr(oldKeyStart.size())] = (*it).second;
					}
				}
			}



			//Create the moleculeType and register any symmetric sites we may have...
			MoleculeType *mt = new MoleculeType(typeName,compLabels,defaultCompState,possibleComponentStates,isIntegerComponent,isPopulation,s);
			mt->addEquivalentComponents(identicalComponents);

			//Finally, clear the states and binding site labels that we read in
			compLabels.clear();
			defaultCompState.clear();
			possibleComponentStates.clear();
			identicalComponents.clear();
			isIntegerComponent.clear();
			firstSymSiteToAppend.clear();
		}

		//Getting here means we read everything we could successfully
		return true;
	} catch (...) {
		//Uh oh! we got some unknown exception thrown, so we must abort!
		cerr<<"Caught some unknown error when creating MoleculeTypes."<<endl;
		return false;
	}

	return false;
}




// AS2023 - this call can now return a string which is the 
// log of the initial species to be written into the event
// log file eventually

static bool processSingleSpecies(
		TiXmlElement * pSpec,
		System * s,
		map <string,double> &parameter,
		map<string,int> &allowedStates,
		bool verbose,
		vector <string> &operations,
		vector <int> &mgids,
		vector <int> &mids)
{
	try {
		//A vector to hold molecules as we are creating the species
		vector < vector <Molecule *> > molecules;

		//A vector that maps binding site ids into a molecule location in the molecules vector
		//and the name of the binding site
		map <string, string> bSiteSiteMapping;
		map <string, int> bSiteMolMapping;

		vector <string> stateName;
		vector <double> stateValue;

		vector<string>::iterator snIter;


			//First get the species name and make sure it exists
			string speciesName;
			if(!pSpec->Attribute("id")) {
				cerr<<"Species tag without a valid 'id' attribute.  Quiting"<<endl;
				// AS2023 - fails now return empty strings
				return false;
			} else {
				speciesName = pSpec->Attribute("id");
			}

			// AS2023 - get the compartment for this species
			Compartment *speciesCompartment = NULL;
			if (pSpec->Attribute("compartment")) {
				string compartmentId = pSpec->Attribute("compartment");
				speciesCompartment = s->getCompartment(compartmentId);
				if (!speciesCompartment) {
					cerr << "!!!Error. Species '" << speciesName << "' refers to unknown compartment '" << compartmentId << "'. Quitting" << endl;
					return false;
				}
			} else {
				speciesCompartment = s->getDefaultCompartment();
			}



			//Get the number of molecules of this species to create
			string specCount;
			if(!pSpec->Attribute("concentration")) {
				cerr<<"Species "<<speciesName<<" does not have a 'concentration' attribute.  Quitting"<<endl;
				// AS2023 - fails now return empty strings
				return false;
			} else {
				specCount = pSpec->Attribute("concentration");
			}

			//Read the number of this species: a number (19.703, 2e4) or the name of a parameter.
			double specCountValue=0;
			try {
				specCountValue = NFutil::convertToDouble(specCount);
			} catch (std::runtime_error &e1) {
				if(parameter.find(specCount)==parameter.end()) {
					cerr<<"Could not find parameter: "<<specCount<<" when creating species "<<speciesName<<". Quitting"<<endl;
					// AS2023 - fails now return empty strings
					return false;
				}
				specCountValue = parameter.find(specCount)->second;
			}

			//Round to the nearest whole number, halves up, as BioNetGen's SSA (run_network)
			//does, so that simulate_nf and simulate({method=>"ssa"}) start from the same
			//counts. NFsim used to truncate (#160).
			if(specCountValue >= (double)INT_MAX) {
				cerr<<"The amount of species "<<speciesName<<" ("<<specCount<<") is too large. Quitting"<<endl;
				return false;
			}
			double specCountRounded = floor(specCountValue + 0.5);
			int specCountInteger = (int)specCountRounded;
			if(specCountValue >= 0 && specCountRounded != specCountValue) {
				cout<<"Warning: the amount of species ";
				if(pSpec->Attribute("name")) cout<<pSpec->Attribute("name");
				else cout<<speciesName;
				cout<<" ("<<specCount;
				if(parameter.find(specCount)!=parameter.end())
					cout<<" = "<<specCountValue;
				cout<<") is not a whole number; rounded to "<<specCountInteger<<"."<<endl;
			}

			//Make sure we didn't try to create a negative number of molecules
			if(specCountInteger<0) {
				cerr<<"I cannot, in good conscience, make a negative number ("<<specCount<<") of species when creating species "<<speciesName<<". Quitting"<<endl;
				// AS2023 - fails now return empty strings
				return false;
			}

			// Parse Fixed attribute
			bool speciesIsFixed = false;
			if (pSpec->Attribute("Fixed")) {
				string fixedVal = pSpec->Attribute("Fixed");
				if (fixedVal == "1") {
					speciesIsFixed = true;
				}
			}

			// Removed this next check!!
			// We need to instantiate a population species, even if it does not
			// currently have a positive species count.  --Justin.
			/*
			// If we're not going to make anything, well, then, don't make anything silly!  Stop here!
			if(specCountInteger==0) {
				if(verbose) cout<<"\t\tNot creating any instances of the Species: "<<speciesName<<" because you said I should make zero of them."<<endl;
				continue;
			}
			*/


			//Make sure we have some molecules in our list of species
			TiXmlElement *pListOfMol = pSpec->FirstChildElement("ListOfMolecules");
			if(!pListOfMol) {
				cerr<<"Species "<<speciesName<<" contains no molecules!  I think that was a mistake, on your part, so I'm done."<<endl;
				// AS2023 - fails now return empty strings
				return false;
			}


			// Give our users a nice little message...
			if(verbose) cout<<"\t\tCreating "<<specCountInteger<<" instances of the Species: "<<speciesName<<endl;

			/////////////////////////////////////////////////////////////////////////////////////////////////
			// Now loop through the molecules
			bool found_population = false;
			bool found_particle = false;
			Compartment *fixedCompartment = speciesCompartment;
			vector <int> fixedStates;
			bool firstMolecule = true;
			TiXmlElement *pMol;
			for ( pMol = pListOfMol->FirstChildElement("Molecule"); pMol != 0; pMol = pMol->NextSiblingElement("Molecule"))
			{
				// only one molecule per population species!!  --justin
				if ( found_population )
				{
					cerr << "!!!Error.  More than one population molecule when creating species '"
					     << speciesName << "'. Quitting"<<endl;
					// AS2023 - fails now return empty strings
					return false;
				}

				//First get the type of molecule and retrieve the moleculeType object from the system
				string molName, molUid;
				if(!pMol->Attribute("name") || ! pMol->Attribute("id"))  {
					cerr<<"!!!Error.  Invalid 'Molecule' tag found when creating species '"<<speciesName<<"'. Quitting"<<endl;
					// AS2023 - fails now return empty strings
					return false;
				} else {
					molName = pMol->Attribute("name");
					molUid = pMol->Attribute("id");
				}

				Compartment *moleculeCompartment = speciesCompartment;
				if (pMol->Attribute("compartment")) {
					string compartmentId = pMol->Attribute("compartment");
					moleculeCompartment = s->getCompartment(compartmentId);
					if (!moleculeCompartment) {
						cerr << "!!!Error. Seed molecule '" << molUid
						     << "' refers to unknown compartment '" << compartmentId
						     << "'. Quitting" << endl;
						return false;
					}
				}
				if (firstMolecule) {
					fixedCompartment = moleculeCompartment;
					firstMolecule = false;
				}

				//Skip anything that is null or trash molecule
				if(molName=="Null" || molName=="NULL" || molName=="null") {
					if(verbose) cout<<"\t\t\tSkipping a null molecule in species declaration"<<endl;
					continue;
				}
				if(molName=="Trash" || molName=="TRASH" || molName=="trash" ) {
					if(verbose) cout<<"\t\t\tSkipping a trash molecule in species declaration"<<endl;
					continue;
				}


				// Identify the moleculeType if we can (note that this call could potentially kill our code if we can't find the type);
				MoleculeType *mt = s->getMoleculeTypeByName(molName);
				if(verbose) cout<<"\t\t\tIncluding Molecule of type: "<<molName<<" with local id: " << molUid<<endl;

				// check if this is a population molecule type  --justin
				if ( mt->isPopulationType() )
					found_population = true;
				else
					found_particle = true;

				// we can't mix populations and agents!  --justin
				if ( found_population  &&  found_particle )
				{
					cerr << "!!!Error.  Found mixed population and agent molecule types when creating species '"
					     << speciesName << "'. Quitting"<<endl;
					// AS2023 - fails now return empty strings
					return false;
				}

				vector <string> usedComponentNames;

				//Loop through the components of the molecule in order to set state values
				TiXmlElement *pListOfComp = pMol->FirstChildElement("ListOfComponents");
				if(pListOfComp)
				{
					TiXmlElement *pComp;
					for ( pComp = pListOfComp->FirstChildElement("Component"); pComp != 0; pComp = pComp->NextSiblingElement("Component"))
					{
					
						//Get the basic properties of the component
						string compId,compName,compBondCount;
						if(!pComp->Attribute("id") || !pComp->Attribute("name") || !pComp->Attribute("numberOfBonds")) {
							cerr<<"!!!Error.  Invalid 'Component' tag found when creating '"<<molUid<<"' of species '"<<speciesName<<"'. Quitting"<<endl;
							// AS2023 - fails now return empty strings
							return false;
						} else {
							compId=pComp->Attribute("id");
							compName = pComp->Attribute("name");
							compBondCount = pComp->Attribute("numberOfBonds");
						}

					/*	// Get component index from name (first symmetric component ok),
						// then check if this is an integer component.  --justin
						bool isIntegerComp;
						int compIndex;
						compIndex = mt->getCompIndexFromName(compName);
						isIntegerComp = mt->isIntegerComponent( compIndex );
					*/


						//First, if the site is symmetric, we have to relabel it correctly...
						if(mt->isEquivalentComponent(compName)) {
							int *eqCompClass; int n_eqComp;
							mt->getEquivalencyClass(eqCompClass,n_eqComp,compName);


							bool couldPlaceSymComp=false;
							for(int eq=0; eq<n_eqComp;eq++) {
								string eqCompNameToCompare=mt->getComponentName(eqCompClass[eq]);
								bool foundMatch=false;
								for (const auto& name : usedComponentNames) {
									if (name == eqCompNameToCompare) {
										foundMatch = true;
										break;
									}
								}
								if(!foundMatch) {
									usedComponentNames.push_back(eqCompNameToCompare);
									compName=eqCompNameToCompare;
									couldPlaceSymComp=true;
									break;
								} else {
								}
							}
							if(!couldPlaceSymComp) {
								cout<<"Too many symmetric sites specified, when creating species: "<<speciesName<<endl;
								// AS2023 - fails now return empty strings
								return false;
							}
						} else {
							bool foundDuplicate = false;
							for (const auto& name : usedComponentNames) {
								if (name == compName) {
									foundDuplicate = true;
									break;
								}
							}
							if(foundDuplicate) {
								cout<<"Specified the same component multiple times, when creating species: "<<speciesName<<endl;
								// AS2023 - fails now return empty strings
								return false;
							}
							usedComponentNames.push_back(compName);
						}


						//If it is a state, treat it as such
						string compStateValue;
						if(pComp->Attribute("state"))
						{
							//First grab the states value as a string
							compStateValue = pComp->Attribute("state");
							if(allowedStates.find(molName+"_"+compName+"_"+compStateValue)==allowedStates.end()) {
								cerr<<"You are trying to create a molecule of type '"<<molName<<"', but you gave an "<<endl;
								cerr<<"invalid state! The state you gave was: '"<<compStateValue<<"'.  Quitting now."<<endl;
								// AS2023 - fails now return empty strings
								return false;
							} else {

								//State is a valid allowed state, so push it onto our list
								int stateValueInt = allowedStates.find(molName+"_"+compName+"_"+compStateValue)->second;
								stateName.push_back(compName);
								stateValue.push_back(stateValueInt);
							}
						}


						//finally, we have to add the b site mapping that will let us later
						//easily connect binding sites with the molecules involved
						bSiteSiteMapping[compId] = compName;
						bSiteMolMapping[compId] = molecules.size();
					}
				}
				else
				{
					if ( mt->getNumOfComponents() > 0 )	{
						cout<<"!!! warning: no list of components specified for molecule: '"<<molUid<<"' of species '"<<speciesName<<"'"<<endl;
					}
				}
				usedComponentNames.clear();

				// Record exact component states for fixed species (default for any
				// component not explicitly named on the seed molecule).
				if (speciesIsFixed) {
					fixedStates.clear();
					for (int c = 0; c < mt->getNumOfComponents(); c++) {
						fixedStates.push_back(mt->getDefaultComponentState(c));
					}
					int k = 0;
					for (snIter = stateName.begin(); snIter != stateName.end(); k++, snIter++) {
						fixedStates.at(mt->getCompIndexFromName(*snIter)) = (int)stateValue.at(k);
					}
				}


				//loop to create the actual molecules of this type
				vector <Molecule *> currentM;
				molecules.push_back(currentM);

				if ( !found_population )
				{
					for(int m=0; m<specCountInteger; m++)
					{
						Molecule *mol = mt->genDefaultMolecule(moleculeCompartment);
						// AS2023 - storing what has been generated, we need both the ID of the 
						// molecule type as well as the global ID that's assigned to the instance
						mids.push_back(mol->getMoleculeType()->getTypeID());
						mgids.push_back(mol->getUniqueID());

						//Loop through the states and set the ones we need to set
						int k=0;
						for(snIter = stateName.begin(); snIter != stateName.end(); k++, snIter++ )
						{
							mol->setComponentState((*snIter), (int)stateValue.at(k));
							
							// AS2023 - this is here to reduce the number of operations written
							// note that the default molecule starts the component state at the 
							// 0th state so any time we manually set that right after generating
							// a default one, that's a reduntant operation
							if ((int)stateValue.at(k)!=0) {
								operations.push_back("[\"StateChange\"," + 
								to_string(mol->getUniqueID()) + "," + 
								to_string(mol->getMoleculeType()->getCompIndexFromName((*snIter))) + "," + 
								to_string((int)stateValue.at(k)) + "]");
							}
							
						}

						molecules.at(molecules.size()-1).push_back(mol);
					}
				}
				// handle population case (only create one instance of this molecule type) --Justin
				else
				{
					Molecule *mol = mt->genDefaultMolecule(moleculeCompartment);
					// set population
					mol->setPopulation( specCountInteger );

					//Loop through the states and set the ones we need to set
					int k=0;
					for(snIter = stateName.begin(); snIter != stateName.end(); k++, snIter++ )
						mol->setComponentState((*snIter), (int)stateValue.at(k));

					molecules.at(molecules.size()-1).push_back(mol);

				}

				//Reset the states for the next wave...
				stateName.clear();
				stateValue.clear();
			}


			///////////////////////////////////////////////////////////////
			//Here is where we add the bonds to the molecules in this species
			TiXmlElement *pListOfBonds = pListOfMol->NextSiblingElement("ListOfBonds");
			if(pListOfBonds)
			{
				// Complain and quit if this is a population species (no bonds allowed!)
				//  --Justin, 4Mar2011
				if ( found_population )
				{
					cerr << "!! Attempt to create illegal bond in population species: "
					     << speciesName << ".  Quitting." << endl;
					// AS2023 - fails now return empty strings
					return false;
				}

				//First get the information on the bonds in the complex
				TiXmlElement *pBond;
				for ( pBond = pListOfBonds->FirstChildElement("Bond"); pBond != 0; pBond = pBond->NextSiblingElement("Bond"))
				{
					string bondId, bSite1, bSite2;
					if(!pBond->Attribute("id") || !pBond->Attribute("site1") || !pBond->Attribute("site2")) {
						cerr<<"!! Invalid Bond tag for species: "<<speciesName<<".  Quitting."<<endl;
						// AS2023 - fails now return empty strings
						return false;
					} else {
						bondId = pBond->Attribute("id");
						bSite1 = pBond->Attribute("site1");
						bSite2 = pBond->Attribute("site2");
					}


					//Get the information on this bond that tells us which molecules to connect
					try {
						auto it_site1 = bSiteSiteMapping.find(bSite1);
						string bSiteName1 = it_site1->second;
						int bSiteMolIndex1 = bSiteMolMapping.find(bSite1)->second;
						auto it_site2 = bSiteSiteMapping.find(bSite2);
						string bSiteName2 = it_site2->second;
						int bSiteMolIndex2 = bSiteMolMapping.find(bSite2)->second;

						for(int j=0;j<specCountInteger;j++) {
							Molecule::bind( molecules.at(bSiteMolIndex1).at(j),bSiteName1.c_str(),
											molecules.at(bSiteMolIndex2).at(j),bSiteName2.c_str());
							// AS2023 - we keep track of what operations is required to generate the 
							// correct initial state. These are equivalent operations to what happens
							// during actual reactions/events
							operations.push_back("[\"AddBond\"," + 
								to_string(molecules.at(bSiteMolIndex1).at(j)->getUniqueID()) + "," + 
								to_string(molecules.at(bSiteMolIndex1).at(j)->getMoleculeType()->getCompIndexFromName(bSiteName1.c_str())) + "," +
								to_string(molecules.at(bSiteMolIndex2).at(j)->getUniqueID()) + "," + 
								to_string(molecules.at(bSiteMolIndex2).at(j)->getMoleculeType()->getCompIndexFromName(bSiteName2.c_str())) + "]");
						}

					} catch (exception& e) {
						cout<<"!!!!Invalid site value for bond: '"<<bondId<<"' when creating species '"<<speciesName<<"'. Quitting"<<endl;
						// AS2023 - fails now return empty strings
						return false;
					}
				}
			}

			// Set the species as fixed if requested
			if (speciesIsFixed) {
				// We expect a single molecule species
				int molCount = 0;
				for (TiXmlElement *m = pListOfMol->FirstChildElement("Molecule"); m != nullptr; m = m->NextSiblingElement("Molecule")) {
					molCount++;
				}
				TiXmlElement *pFixedBonds = pListOfMol->NextSiblingElement("ListOfBonds");
				bool fixedHasBond = pFixedBonds && pFixedBonds->FirstChildElement("Bond");
				if (molCount > 1) {
					cerr << "ERROR: Fixed multi-molecule species '" << speciesName
						 << "' is not supported in NFsim. Only single-molecule fixed species are supported." << endl;
					return false;
				} else if (fixedHasBond) {
					cerr << "ERROR: Fixed species '" << speciesName << "'"
						 << (pSpec->Attribute("name") ? string(" (") + pSpec->Attribute("name") + ")" : string())
						 << " has a bond, which is not supported in NFsim."
						 << " Only single-molecule fixed species with no bonds are supported." << endl;
					return false;
				} else if (found_population) {
					cerr << "ERROR: Fixed species '" << speciesName << "'"
						 << (pSpec->Attribute("name") ? string(" (") + pSpec->Attribute("name") + ")" : string())
						 << " is of a population molecule type, which is not supported in NFsim."
						 << " Only fixed species of particle molecule types are supported." << endl;
					return false;
				} else {
					TiXmlElement *pFirstMol = pListOfMol->FirstChildElement("Molecule");
					if (pFirstMol && pFirstMol->Attribute("name")) {
						string moleculeTypeName = pFirstMol->Attribute("name");
						MoleculeType *mt = s->getMoleculeTypeByName(moleculeTypeName);
						if (mt != nullptr) {
							mt->addFixedSpecies(fixedStates, specCountInteger, fixedCompartment);
							if (verbose) {
								cout << "\t\tSpecies '" << speciesName << "' of type '" << moleculeTypeName
									 << "' marked as FIXED with count " << specCountInteger << endl;
							}
						}
					}
				}
			}

			//Tidy up and clear the lists for the next species
			vector< vector <Molecule *> >::iterator mIter;
			for(mIter = molecules.begin(); mIter != molecules.end(); mIter++ ) {
				(*mIter).clear();
			}

			molecules.clear();
			bSiteMolMapping.clear();
			bSiteSiteMapping.clear();
		
	} catch (...) {
		cerr<<"Caught some unknown error when processing a single Species."<<endl;
		return false;
	}
	return true;
}

static string buildInitialStateLog(
		const vector <int> &mgids,
		const vector <int> &mids,
		const vector <string> &operations)
{
string logstr = "    \"initialState\": {\n";
		logstr += "      \"molecule_array\": [\n";
		if (mgids.size()>0){
			// AS2023 - to add compression we make the full molecule type
			// vector first
			int molec_size = *max_element(mgids.begin(), mgids.end());
			molec_size+=1;
			vector <int> molec_vec;
			for(unsigned int isi=0; isi<molec_size; isi++) {
				molec_vec.push_back(-1);
			}
			unsigned int mgidsSize = mgids.size();
			for(unsigned int img=0; img<mgidsSize; img++) {
				molec_vec[mgids[img]] = mids[img];
			}
			// AS2023 - now we use it to compress the initial state vector
			int last_val = molec_vec[0];
			int val_ctr = 1;
			unsigned int molecVecSize = molec_vec.size();
			for(unsigned int ici=1; ici<molecVecSize; ici++) {
				if (molec_vec[ici]!=last_val) {
					logstr += "        [" + to_string(last_val) + "," + to_string(val_ctr) + "],\n";
					last_val = molec_vec[ici];
					val_ctr = 1;
				} else {
					val_ctr += 1;
				}
			}
			logstr += "        [" + to_string(last_val) + "," + to_string(val_ctr) + "]\n";
			// logstr += "        [" + to_string(last_val) + "," + to_string(val_ctr) + "],\n";
			// // AS 2023 
			// logstr.erase(logstr.end()-2, logstr.end());
		}
		logstr += "      ],\n";

		// AS2023
		logstr += "      \"ops\": [\n ";
		int operationsSize = operations.size();
		for(int k=0;k<operationsSize;k++) {
			logstr += "        " + operations[k] + ",\n";
		}
		// AS2023
		// finalize the ops list
		if (operationsSize > 0) {
			logstr.pop_back();
			logstr.pop_back();
			logstr += "\n      ]\n";
		} else {
			// just trim the trailing space if we didn't add any operations
			logstr.pop_back();
			logstr += "]\n";
		}
		logstr += "    },\n";
		

		// s->printAllMoleculeTypes();


		// AS2023 - If we got here, then we are indeed successful
		// and we are returning the log
		return logstr;
}


// AS2023 - this call can now return a string which is the
// log of the initial species to be written into the event
// log file eventually
string NFinput::initStartSpecies(
		TiXmlElement * pListOfSpecies,
		System * s,
		map <string,double> &parameter,
		map<string,int> &allowedStates,
		bool verbose)
{
	try {
		vector <string> operations;
		vector <int> mgids;
		vector <int> mids;

		TiXmlElement *pSpec;
		for ( pSpec = pListOfSpecies->FirstChildElement("Species"); pSpec != 0; pSpec = pSpec->NextSiblingElement("Species"))
		{
			if (!processSingleSpecies(pSpec, s, parameter, allowedStates, verbose, operations, mgids, mids)) {
				return "";
			}
		}

		return buildInitialStateLog(mgids, mids, operations);
	} catch (...) {
		cerr<<"Caught some unknown error when creating Species."<<endl;
		return "";
	}
	return "";
}

bool NFinput::initReactionRulePermutation(
		TiXmlElement * pRxnRule,
		System * s,
		map <string,double> &parameter,
		map<string,int> &allowedStates,
		bool blockSameComplexBinding,
		bool verbose,
		int &suggestedTraversalLimit,
		map <string, int> &reaction_name_id_map,
		int &reaction_count,
		vector < map <string,component> > &permutations,
		unsigned int p)
{
				map <string,component> symMap = permutations.at(p);


				//Grab the name of the rule
				string rxnName;
				if(!pRxnRule->Attribute("id")) {
					cerr<<"ReactionRule tag without a valid 'id' attribute.  Quiting"<<endl;
					return false;
				} else {
					rxnName = pRxnRule->Attribute("id");
					if(pRxnRule->Attribute("name")) {
						rxnName = pRxnRule->Attribute("name");
					}

					if(permutations.size()>1) {
						stringstream out; out << (p+1);
						rxnName = rxnName + "_sym" + out.str();
					}
				}
				if(verbose) cout<<"\t\tCreating Reaction Rule: "<<rxnName<<endl;

				// grab symmetry factor, if any..
				bool useSymmetryFactor = false;
				double symmetryFactor = 1.0;
				if (pRxnRule->Attribute("symmetry_factor"))
				{
					try {
						symmetryFactor = NFutil::convertToDouble(pRxnRule->Attribute("symmetry_factor"));
						if ( symmetryFactor <= 0.0 ) throw std::runtime_error("Symmetry Factor must be a positive value!");
						useSymmetryFactor = true;
						if (verbose) cout << "\t\t\tUsing symmetry factor = " << symmetryFactor << endl;
					} catch (std::runtime_error &e1) {
						cerr<<"Error!! Symmetry Factor for ReactionRule "<<rxnName<<" was not set properly.  quitting."<<endl;
						exit(1);
					}
				}

				//First, read in the template molecules using these data structures
				// maps reactant pattern ids to TemplateMolecule pointers
				map <string,TemplateMolecule *> reactants;
				// maps product pattern ids to TemplateMolecule pointers
				map <string,TemplateMolecule *> products;
				// maps component ids to component objects
				map <string, component> comps;
				// points to TemplateMolecules for Reactants
				vector <TemplateMolecule *> templates;
				vector <Compartment *> reactantCompartments;
				// map reactant ids to positional indexes
				map <string, int> reactantIndexMap;
				// points to TemplateMolecules for AddMoleculeTransforms
				vector <TemplateMolecule *> addmol_templates;



				//  Read in the Reactant Patterns for this rule
				TiXmlElement *pListOfReactantPatterns = pRxnRule->FirstChildElement("ListOfReactantPatterns");
				if(!pListOfReactantPatterns) {
					cout<<"!!!!!!!!!!!!!!!!!!!!!!!! Warning:: ReactionRule "<<rxnName<<" contains no reactant patterns!"<<endl;
					return true;
				}

					// Check for matchOnce on the reaction rule itself
					bool ruleMatchOnce = false;
					if (pRxnRule->Attribute("matchOnce")) {
						string moVal = pRxnRule->Attribute("matchOnce");
						ruleMatchOnce = (moVal == "1" || moVal == "true" || moVal == "True");
					}

				TiXmlElement *pReactant;
					vector<bool> matchOnceList;
				for ( pReactant = pListOfReactantPatterns->FirstChildElement("ReactantPattern"); pReactant != 0; pReactant = pReactant->NextSiblingElement("ReactantPattern"))
				{
					const char *reactantName = pReactant->Attribute("id");
					if(!reactantName) {
						cerr<<"Reactant tag in reaction "<<rxnName<<" without a valid 'id' attribute.  Quiting"<<endl;
						return false;
					}
					if(verbose) cout<<"\t\t\tReading Reactant Pattern: "<<reactantName<<endl;

						bool reactantMatchOnce = ruleMatchOnce;
						if (pReactant->Attribute("matchOnce")) {
							string moVal = pReactant->Attribute("matchOnce");
							reactantMatchOnce = (moVal == "1" || moVal == "true" || moVal == "True");
						}
						matchOnceList.push_back(reactantMatchOnce);

					TiXmlElement *pListOfMols = pReactant->FirstChildElement("ListOfMolecules");
					if(pListOfMols) {
						Compartment *reactantCompartment = NULL;
						if (!resolvePatternCompartment(pReactant, s, reactantCompartment)) return false;
						if (!reactantCompartment) {
							for (TiXmlElement *molecule = pListOfMols->FirstChildElement("Molecule"); molecule;
								 molecule = molecule->NextSiblingElement("Molecule")) {
							if (!molecule->Attribute("compartment")) continue;
							Compartment *candidate = s->getCompartment(molecule->Attribute("compartment"));
							if (!candidate) {
								cerr << "Error: reaction " << rxnName << " refers to unknown reactant compartment '"
									 << molecule->Attribute("compartment") << "'." << endl;
								return false;
							}
							if (!reactantCompartment || candidate->getSpatialDimensions() < reactantCompartment->getSpatialDimensions())
								reactantCompartment = candidate;
						}
						}
						reactantCompartments.push_back(reactantCompartment);
						/* At this point, only the first reactant molecule is sent back as a template - rasi */
						TemplateMolecule *tm = readPattern(pListOfMols, s, parameter, allowedStates, reactantName, reactants, comps, symMap, verbose, suggestedTraversalLimit);
						if(tm==NULL) return false;
						templates.push_back(tm);
						reactantIndexMap[string(reactantName)] = templates.size() - 1;
					}
					else {
						cerr<<"Reactant pattern "<<reactantName <<" in reaction "<<rxnName<<" without a valid 'ListOfMolecules'!  Quiting."<<endl;
						return false;
					}
				}

		


				///////////////////////////////////////////////////////////////////////////////////////////////////////////////////
				vector<Compartment*> productCompartments;
				//Read in the list of operations we need to perform in this rule
				TiXmlElement *pListOfOperations = pRxnRule->FirstChildElement("ListOfOperations");
				if ( !pListOfOperations )
				{
					cout<<"!!!!!!!!!!!!!!!!!!!!!!!! Warning:: ReactionRule "<<rxnName<<" contains no operations!  This rule will do nothing!"<<endl;
					return true;
				}


				//Find new molecule creations before we creating the transformation set!
				// This has to be done first so we know how many extra mappingSets we'll
				// need for new product molecules in the TransformationSet
				//   --Justin, 2May2011

				//As new product molecules are identified, we'll create components and
				// add them to the 'comps' map. THen we'll be able to apply further
				// transformations to the new molecules later on.

				// I'm pretty sure we don't need to worry about symmetry here.
				//   --Justin

				// remember added product ids, to avoid adding something more than once
				vector <string>            addedProductPatterns;
				// remember MoleculeCreator objects
				vector <MoleculeCreator *> moleculeCreatorsList;

				TiXmlElement *pAdd;
				for ( pAdd = pListOfOperations->FirstChildElement("Add");
						pAdd != 0;  pAdd = pAdd->NextSiblingElement("Add") )
				{

					//Make sure all the information about the state change is here
					string id;       // the full molecule id
					string patt_id;  // the pattern id

					if ( !pAdd->Attribute("id") )
					{
						cerr << "A specified Add operation in ReactionClass: '" << rxnName << "' does not\n"
						     << "have a valid id attribute.  Quitting." << endl;
						return false;
					}

					id = pAdd->Attribute("id");


					//Now make sure we're not adding something twice...
					bool foundAddedPattern = false;
					unsigned int numAddedPatterns = addedProductPatterns.size();
					for ( unsigned int appIndex=0; appIndex<numAddedPatterns; appIndex++ )
					{
						if( addedProductPatterns.at(appIndex).compare(id)==0 )
						{
							foundAddedPattern = true;
							break;
						}
					}
					if ( !foundAddedPattern )
					{
						addedProductPatterns.push_back(id);
					}
					else continue;


					if(verbose) cout<<"\t\t\t***Identified addition of product: "+id+"."<<endl;

					// Some preprocessing of the ID to make sure we are getting the right thing
					//First, check if we are pointing to a molecule - if we are, we have to stop
					//this nonsense! (current BNGL returns add transforms for each molecule, not
					//per the entire pattern...)  [Michael]

					// Pointing to molecules is more general, because we might
					//  want to create a molecule and then bind it to an existing molecule.
					//  And if we need to create an entire species, we create each molecule and
					//  then perform bond operations. Going forward, we should create new molecules
					//  one at a time. --Justin, 2Mar2011

					// Extract pattern substring
					int M_position = id.find("M");
					if ( M_position >= 0 )
					{
						patt_id = id.substr(0,M_position-1);
					}
					else
					{
						cerr << "Error:: ReactionClass " << rxnName << " contains an Add transform\n"
						     << "with id that does not refer to a molecule." << endl;
						return false;
					}


					//Go get the product pattern we need which will specify how to make this new species
					TiXmlElement *pListOfProductPatterns = pRxnRule->FirstChildElement("ListOfProductPatterns");
					if ( !pListOfProductPatterns )
					{
						cerr << "Error:: ReactionRule " << rxnName << " contains no product patterns,\n"
						     << "but needs at least one to add a molecule creation rule!" << endl;
						return false;
					}

					bool found_mol = false;
					TiXmlElement * pProduct;
					for ( pProduct = pListOfProductPatterns->FirstChildElement("ProductPattern");
							pProduct != 0; pProduct = pProduct->NextSiblingElement("ProductPattern") )
					{
						//First extract out the product Id
						string productName;
						if( !pProduct->Attribute("id") )
						{
							cerr<<"Product pattern in ReactionRule "+rxnName+" does not have a valid id attribute!"<<endl;
							return false;
						}
						productName = pProduct->Attribute("id");

						// If this isn't the pattern we're looking for, go onto the next pattern
						if ( productName != patt_id ) continue;

						TiXmlElement *pListOfMols = pProduct->FirstChildElement("ListOfMolecules");

						if( pListOfMols==NULL )
						{
							cerr << "Reactant product pattern " << productName << " in reaction\n"
							     << rxnName << " without a valid 'ListOfMolecules'!  Quiting." << endl;
							return false;
						}

						TiXmlElement * pMolecule;
						for ( pMolecule = pListOfMols->FirstChildElement("Molecule");
								pMolecule != 0;  pMolecule = pMolecule->NextSiblingElement("Molecule") )
						{
							//First extract out the molecule Id
							string moleculeName;
							if ( !pMolecule->Attribute("id") )
							{
								cerr << "Product molecule in ReactionRule " << rxnName << " does not\n"
								     << "have a valid id attribute!" << endl;
								return false;
							}

							moleculeName = pMolecule->Attribute("id");

							// Is this the molecule we're looking for?
							if ( moleculeName != id ) continue;


							// This will create templates and components for the product molecule and its sites
							//  (also handles increment population transforms!)
							bool ok = NFinput::readProductMolecule(
									      pMolecule, s, parameter, allowedStates,
										  productName, moleculeCreatorsList,
										  comps, productCompartments, verbose );

							if( !ok )
							{
								cerr << "Some problem reading product molecule for Add transform in reaction "
								     << rxnName << "." << endl;
								return false;
							}

							// if we haven't found a problem yet, then we found the right molecule
							//  (even if the molecule is being ignored, like null
							found_mol = true;
							break;
						}
						if (found_mol) break;
					}

					// make sure we found the molecule!
					if ( !found_mol )
					{
						cerr << "Could not find product molecule '" << id << "' referenced in\n"
						     << "Add transform in reaction " << rxnName << "." << endl;
						return false;
					}
				}
				
				//  Read in the Product Patterns for this rule
				TiXmlElement *pListOfProductPatterns = pRxnRule->FirstChildElement("ListOfProductPatterns");
				if(!pListOfProductPatterns) {
					cout<<"!!!!!!!!!!!!!!!!!!!!!!!! Warning:: ReactionRule "<<rxnName<<" contains no product patterns!"<<endl;
					return true;
				}

				TiXmlElement *pProduct;
				unsigned int numProductPatterns = 0;
				for ( pProduct = pListOfProductPatterns->FirstChildElement("ProductPattern"); pProduct != 0; pProduct = pProduct->NextSiblingElement("ProductPattern"))
				{
					numProductPatterns++;
					const char *productName = pProduct->Attribute("id");
					if(!productName) {
						cerr<<"Product tag in reaction "<<rxnName<<" without a valid 'id' attribute.  Quiting"<<endl;
						return false;
					}
					if(verbose) cout<<"\t\t\tReading Product Pattern: "<<productName<<endl;

					TiXmlElement *pListOfMols = pProduct->FirstChildElement("ListOfMolecules");
					if(pListOfMols) {
						/* At this point, only the first reactant molecule is sent back as a template - rasi */
						if (!readTemplatePattern(pListOfMols, s, allowedStates, productName, products, comps, symMap, verbose)) return false;
					}
					else {
						cerr<<"Product pattern "<<productName <<" in reaction "<<rxnName<<" without a valid 'ListOfMolecules'!  Quiting."<<endl;
						return false;
					}
				}

				
				// Read in the reactant-product maps for this rule
				// Arvind Rasi Subramaniam
				TiXmlElement *pListOfMaps = pRxnRule->FirstChildElement("Map");
				if(!pListOfMaps) {
					cout<<"!!!!!!!!!!!!!!!!!!!!!!!! Warning:: ReactionRule "<<rxnName<<" contains no reactant-product maps!"<<endl;
					return true;
				}
				TiXmlElement *pMap;
				string reactantId, productId;
				for ( pMap = pListOfMaps->FirstChildElement("MapItem"); pMap != 0; pMap = pMap->NextSiblingElement("MapItem"))
				{
					// sourceID and targetID might be absent for molecules being created or degraded
					if ( !pMap->Attribute("sourceID") || !pMap->Attribute("targetID") ) {
						continue;
					}
					reactantId = pMap->Attribute("sourceID");
					productId = pMap->Attribute("targetID");
					if ((reactantId.size() == 0) || (productId.size() == 0)) {
						cerr<<"Map in reaction "<<rxnName<<" without a valid reactant or product ID.  Quiting"<<endl;
						return false;
					}
					// Assign reactant and product template molecules to each
					// other if they exist. Arvind Rasi Subramaniam
					auto reactantIt = reactants.find(reactantId);
					auto productIt = products.find(productId);
					if ((reactantIt != reactants.end()) &
							(productIt != products.end())) {
						reactantIt->second->setMappedPartner(productIt->second);
						productIt->second->setMappedPartner(reactantIt->second);
					}
				}


				///////////////////////////////////////////////////////////////////////////////////////////////////////////////////
				// Create the TransformationSet so that we can collect all the operations that are specified for this rule
				TransformationSet *ts;
				if ( moleculeCreatorsList.empty() )
				{
					// create transformation set without add molecule transformas
					ts = new TransformationSet(templates);
				}
				else
				{
					// get the templates for added molecules
					vector <MoleculeCreator *>::iterator  mc_iter;
					for ( mc_iter = moleculeCreatorsList.begin();
							mc_iter != moleculeCreatorsList.end();  ++mc_iter )
					{
						addmol_templates.push_back( (*mc_iter)->getTemplateMolecule() );
					}

					// create transformation set with add molecule transforms!
					ts = new TransformationSet( templates, addmol_templates );

					// add molecule creators!
					for ( mc_iter = moleculeCreatorsList.begin();
							mc_iter != moleculeCreatorsList.end();  ++mc_iter )
					{
						if( !ts->addAddMolecule( *mc_iter ) ) return false;
					}
				}

				// Should we use complex bookkeeping?
				ts->setComplexBookkeeping( blockSameComplexBinding );
				ts->setNumProductPatterns(numProductPatterns);

				// A rule that says its products are one complex but never joins them.
				if ( !productPatternsCanForm(pRxnRule) )
				{
					ts->setProductsCannotForm(true);
					cout<<"\nWarning!! ReactionRule "<<rxnName<<" writes molecules in one product pattern that it"<<endl;
					cout<<"never joins by a bond, so they cannot end up in one complex as the rule says."<<endl;
					cout<<"BioNetGen generates no reactions for such a rule.  NFsim will not fire it either,"<<endl;
					cout<<"unless the molecularity checks are turned off with -no-bscb.\n"<<endl;
				}

				// Are we using a symmetry factor?
				if (useSymmetryFactor)
				{
					ts->setSymmetryFactor(symmetryFactor);
				}

				// Parse ListOfExcludeReactants
				// Verified against BNG2 2.9.3 XML output.
				// Format: <ListOfExcludeReactants> contains <Pattern> children directly,
				// with 'id' matching the reactant pattern ID.
				TiXmlElement *pExcludeReactants;
				for (pExcludeReactants = pRxnRule->FirstChildElement("ListOfExcludeReactants");
					 pExcludeReactants != 0; pExcludeReactants = pExcludeReactants->NextSiblingElement("ListOfExcludeReactants"))
				{
					if (!pExcludeReactants->Attribute("id")) {
						cerr << "Error:: ListOfExcludeReactants in " << rxnName << " has no id attribute!" << endl;
						return false;
					}
					string reactantId = pExcludeReactants->Attribute("id");
					if (reactantIndexMap.find(reactantId) == reactantIndexMap.end()) {
						cerr << "Error:: ListOfExcludeReactants references unknown reactant id " << reactantId << " in reaction " << rxnName << endl;
						return false;
					}
					int reactantIndex = reactantIndexMap[reactantId];

					for (TiXmlElement *pPat = pExcludeReactants->FirstChildElement("Pattern"); pPat != 0; pPat = pPat->NextSiblingElement("Pattern")) {
						string patternId = pPat->Attribute("id");
						TiXmlElement *pListOfMols = pPat->FirstChildElement("ListOfMolecules");
						if (pListOfMols) {
							map<string, component> dummyComps, dummySymMap;
							map<string, TemplateMolecule*> dummyTemplates;
							TemplateMolecule *tm = readPattern(pListOfMols, s, parameter, allowedStates, patternId, dummyTemplates, dummyComps, dummySymMap, verbose, suggestedTraversalLimit);
							if (tm != NULL) {
								ts->addExcludeReactant(reactantIndex, tm, dummyTemplates);
							} else {
								cerr << "Error reading pattern for exclude reactants in reaction " << rxnName << endl;
								return false;
							}
						}
					}
				}

				// Parse ListOfIncludeReactants
				// Verified against BNG2 2.9.3 XML output.
				// Format: <ListOfIncludeReactants> contains <Pattern> children directly,
				// with 'id' matching the reactant pattern ID.
				TiXmlElement *pIncludeReactants;
				for (pIncludeReactants = pRxnRule->FirstChildElement("ListOfIncludeReactants");
					 pIncludeReactants != 0; pIncludeReactants = pIncludeReactants->NextSiblingElement("ListOfIncludeReactants"))
				{
					if (!pIncludeReactants->Attribute("id")) {
						cerr << "Error:: ListOfIncludeReactants in " << rxnName << " has no id attribute!" << endl;
						return false;
					}
					string reactantId = pIncludeReactants->Attribute("id");
					if (reactantIndexMap.find(reactantId) == reactantIndexMap.end()) {
						cerr << "Error:: ListOfIncludeReactants references unknown reactant id " << reactantId << " in reaction " << rxnName << endl;
						return false;
					}
					int reactantIndex = reactantIndexMap[reactantId];

					for (TiXmlElement *pPat = pIncludeReactants->FirstChildElement("Pattern"); pPat != 0; pPat = pPat->NextSiblingElement("Pattern")) {
						string patternId = pPat->Attribute("id");
						TiXmlElement *pListOfMols = pPat->FirstChildElement("ListOfMolecules");
						if (pListOfMols) {
							map<string, component> dummyComps, dummySymMap;
							map<string, TemplateMolecule*> dummyTemplates;
							TemplateMolecule *tm = readPattern(pListOfMols, s, parameter, allowedStates, patternId, dummyTemplates, dummyComps, dummySymMap, verbose, suggestedTraversalLimit);
							if (tm != NULL) {
								ts->addIncludeReactant(reactantIndex, tm, dummyTemplates);
							} else {
								cerr << "Error reading pattern for include reactants in reaction " << rxnName << endl;
								return false;
							}
						}
					}
				}

			// Product-side filters (ListOfExcludeProducts / ListOfIncludeProducts)
			// are parsed below, after operations and product anchors are built.


				//Next extract out the state changes
				TiXmlElement *pStateChange;
			int arrheniusStateChangeCount = 0;
			MoleculeType *arrheniusStateMolecule = NULL;
			string arrheniusStateComponent, arrheniusStateFrom, arrheniusStateTo;
			string arrheniusStateSiteId;
				for ( pStateChange = pListOfOperations->FirstChildElement("StateChange"); pStateChange != 0; pStateChange = pStateChange->NextSiblingElement("StateChange"))
				{
					++arrheniusStateChangeCount;
					//Make sure all the information about the state change is here
					string site, finalState;
					if(!pStateChange->Attribute("site") || !pStateChange->Attribute("finalState")) {
						cerr<<"A specified state change operation in ReactionClass: '"+rxnName+"' does not "<<endl;
						cerr<<"have a valid site or finalState attribute.  Quitting."<<endl;
						return false;
					} else {
						site = pStateChange->Attribute("site");
						finalState = pStateChange->Attribute("finalState");
					}

					//First grab the component that is going to change...
					component *c;
					int finalStateInt = 0;
					if(!lookup(c, site, comps, symMap)) return false;
					arrheniusStateMolecule = c->t->getMoleculeType();
					arrheniusStateComponent = c->symPermutationName;
					arrheniusStateSiteId = site;
					// component::stateConstraintLabel is not populated by the XML
					// reader. Resolve the source state directly from the operation's
					// reactant site so state-change energy expansion has its ΔG sign.
					TiXmlElement *stateReactants = pRxnRule->FirstChildElement("ListOfReactantPatterns");
					for (TiXmlElement *pattern = stateReactants ? stateReactants->FirstChildElement("ReactantPattern") : NULL;
						 pattern && arrheniusStateFrom.empty(); pattern = pattern->NextSiblingElement("ReactantPattern")) {
						TiXmlElement *molecules = pattern->FirstChildElement("ListOfMolecules");
						for (TiXmlElement *molecule = molecules ? molecules->FirstChildElement("Molecule") : NULL;
							 molecule && arrheniusStateFrom.empty(); molecule = molecule->NextSiblingElement("Molecule")) {
							TiXmlElement *components = molecule->FirstChildElement("ListOfComponents");
							for (TiXmlElement *component = components ? components->FirstChildElement("Component") : NULL;
								 component; component = component->NextSiblingElement("Component")) {
								if (component->Attribute("id") && site == component->Attribute("id") && component->Attribute("state")) {
									arrheniusStateFrom = component->Attribute("state");
									break;
								}
							}
						}
					}
					arrheniusStateTo = finalState;

					// Check if this is modifying a population (illegal!)
					if ( c->t->getMoleculeType()->isPopulationType() )
					{
						cerr << "Attempt to change state of a population type molecule in ReactionClass: '"
						     << rxnName << "'. Quitting." << endl;
						return false;
					}

					//handle both increment and decrement states first...
					if(finalState=="PLUS") {
						if(!ts->addIncrementStateTransform(c->t,c->symPermutationName)) return false;

						if(verbose) {
							cout<<"\t\t\t***Identified increment state of site: "+c->t->getMoleculeTypeName()+"("+c->symPermutationName;
							cout<<") to new state value: oldStateValue+1"<<endl;
						}
					}
					else if(finalState=="MINUS") {
						if(!ts->addDecrementStateTransform(c->t,c->symPermutationName)) return false;

						if(verbose) {
							cout<<"\t\t\t***Identified decrement state of site: "+c->t->getMoleculeTypeName()+"("+c->symPermutationName;
							cout<<") to new state value: oldStateValue-1"<<endl;
						}

					}
					else {

						//Here, we handle your typical state change operation
						try {

							string lookupname = c->symPermutationName;
							if(allowedStates.find(c->t->getMoleculeTypeName()+"_"+lookupname+"_"+finalState)==allowedStates.end()) {

								//if(c->t->getMoleculeType()->isEquivalentComponent(c->name)) {
								//	lookupname = c->name;
								//}
								//if(allowedStates.find(c->t->getMoleculeTypeName()+"_"+lookupname+"_"+finalState)==allowedStates.end()) {
									cout<<"Error! in NFinput, when looking up state: "<<c->t->getMoleculeTypeName()+"_"+c->symPermutationName+"_"+finalState<<endl;
									cout<<"Could not find this in the list of allowed states!  exiting!"<<endl;
									exit(1);
								//}
							}
							finalStateInt = allowedStates.find(c->t->getMoleculeTypeName()+"_"+lookupname+"_"+finalState)->second;
						} catch (exception& e) {
							cerr<<"Error in adding a state change operation in ReactionClass: '"+rxnName+"'."<<endl;
							cerr<<"It seems that the final state is not valid."<<endl;
							return false;
						}
						if(!ts->addStateChangeTransform(c->t,c->symPermutationName,finalStateInt)) return false;
						if(verbose) {
							cout<<"\t\t\t***Identified state change of site: "+c->t->getMoleculeTypeName()+"("+c->symPermutationName;
							cout<<") to new state value: " + finalState<<endl;
						}
					}
				}


				//Extract out removal of bonds (Must do this before creation of bonds!  Otherwise
				//it is possible to add a bond before another was deleted in the same rule!  This
				//would give you an error!)
				// Capture binding site names for Arrhenius rule expansion (eBNGL)
				string addBondSite1, addBondSite2;
				string addBondSite1Id, addBondSite2Id;
				MoleculeType *addBondType1 = NULL, *addBondType2 = NULL;
				string deleteBondSite1, deleteBondSite2;
				string deleteBondSite1Id, deleteBondSite2Id;
				MoleculeType *deleteBondType1 = NULL, *deleteBondType2 = NULL;
				bool deleteBondSeparatesProducts = true;
				bool deleteBondKeepsProductsConnected = false;
				int deleteBondCount = 0, addBondCount = 0;
				TiXmlElement *pDeleteBond;
				for ( pDeleteBond = pListOfOperations->FirstChildElement("DeleteBond");
						pDeleteBond != 0;  pDeleteBond = pDeleteBond->NextSiblingElement("DeleteBond") )
				{
					//Make sure all the information about the unbinding operation change is here
					string site1,site2;
					if(!pDeleteBond->Attribute("site1") || !pDeleteBond->Attribute("site2")) {
						cerr<<"A specified binding operation in ReactionClass: '"+rxnName+"' does not "<<endl;
						cerr<<"have a valid site1 or site2 attribute.  Quitting."<<endl;
						return false;
					} else {
						site1 = pDeleteBond->Attribute("site1");
						site2 = pDeleteBond->Attribute("site2");
						// Reject operations on newly added molecule species (Product Patterns)
						if (site1.find("_PP") != string::npos || site2.find("_PP") != string::npos) {
							cerr << "A specified DeleteBond operation in ReactionClass: '" << rxnName << "' involves " << endl;
							cerr << "a newly added molecule species, which is invalid.  Quitting." << endl;
							return false;
						}
					}



					component *c1;
					component *c2;
					if(!lookup(c1, site1, comps, symMap)) return false;
					if(!lookup(c2, site2, comps, symMap)) return false;
					++deleteBondCount;
					deleteBondSite1 = c1->symPermutationName;
					deleteBondSite2 = c2->symPermutationName;
					deleteBondSite1Id = site1;
					deleteBondSite2Id = site2;
					deleteBondType1 = c1->t->getMoleculeType();
					deleteBondType2 = c2->t->getMoleculeType();

					//Even though we had to make sure both ends exist, and we really only need one transformation
					//we give both templates so we can check for symmetric unbinding
					// Arvind Rasi Subramaniam: Modified the method below to create
					// an extra empty transformation for the binding partner
					// for inferring connectivity later on.
					// Does the rule write "+" or "." between the two molecules this
					// bond joins? With "+" it may fire only if they really come apart,
					// with "." only if they do not.
					int productRelation = deleteBondProductRelation(pRxnRule, site1, site2);
					if (productRelation == PRODUCTS_UNKNOWN && ts->getNreactants() == 1 && numProductPatterns > 1) {
						// The rule's Map does not say where these molecules go. XML written
						// by old versions of BioNetGen gives its MapItems no targetID at all.
						// Fall back on the rule NFsim used before it read the Map: a rule with
						// one reactant pattern and several product patterns separates the two
						// molecules of every bond it deletes.
						productRelation = PRODUCTS_SEPARATE;
					}
					bool separatesProducts = (productRelation == PRODUCTS_SEPARATE);
					bool keepsProductsConnected = (productRelation == PRODUCTS_TOGETHER);
					deleteBondSeparatesProducts = separatesProducts;
					deleteBondKeepsProductsConnected = keepsProductsConnected;
					if(!ts->addUnbindingTransform(c1->t, c1->symPermutationName, c2->t, c2->symPermutationName, separatesProducts, keepsProductsConnected)) return false;
					if(verbose) {
						cout<<"\t\t\t***Identified unbinding of site: "+c1->t->getMoleculeTypeName()+"("+c1->symPermutationName + ")";
						cout<<" to site " + c2->t->getMoleculeTypeName()+"("+c2->symPermutationName<<")"<<endl;
						if(separatesProducts) cout<<"\t\t\t   (the two molecules must end up in different complexes)"<<endl;
						if(keepsProductsConnected) cout<<"\t\t\t   (the two molecules must stay in one complex)"<<endl;
					}

				}

				//Next extract out the new bonds that are formed
				TiXmlElement *pAddBond;
				for ( pAddBond = pListOfOperations->FirstChildElement("AddBond");
						pAddBond != 0;  pAddBond = pAddBond->NextSiblingElement("AddBond") )
				{
					++addBondCount;
					string site1, site2;
					if( !pAddBond->Attribute("site1") || !pAddBond->Attribute("site2") )
					{
						cerr << "A specified binding operation in ReactionClass: '" << rxnName << "' does not\n"
						     << "have a valid site1 or site2 attribute.  Quitting." << endl;
						return false;
					}
					else
					{
						site1 = pAddBond->Attribute("site1");
						site2 = pAddBond->Attribute("site2");
					}

					// NFsim now is able to add bonds to newly created molecules. While processing
					//  AddMoleculeTransforms, we created components corresponding to new molecules
					//  and inserted maps from site id to component object into 'comps'
					// --Justin, 3Mar2011

					// Adding newly created molecules that are bound turns out to not be compatible with
					// generalized checks for null conditions because in TransformationSet::transform, the
					// null conditions are checked before new molecules are created.  You cannot create
					// new molecules before you check for null conditions, because otherwise if a null
					// condition is met, then the newly created molecules would have to be removed from
					// the system.  But if the new molecules are not created yet, then the check for null
					// conditions creates a segfault in some cases because it is looking into a mappingset
					// that has a null mapping.  Checking for null mappings is insuffecient, because mappings
					// are not required to be cleared after comparisons or usage, thus there can be dangling
					// mappings which will not match null, but still may be incorrect.  The work around implemented
					// here addresses this by creating a new type of transformation that is unique for binding
					// reactions taking place between newly created molecules.  For these binding reactions, a null
					// condition can never be met because molecularity constraints cannot be broken by a new molecule,
					// because that molecule did not exist before.  To check for bonds to new molecules, we use the
					// component lookup name, which if pointing to a reactant (designated in the XML by ..._RP_...),
					// then we know it existed, but if it is pointing to a product (designated by ..._PP_...), we
					// know that it was created by this rule.
					// --michael Aug2011

					component *c1;
					component *c2;

					if ( !lookup( c1, site1, comps, symMap) ) return false;
					if ( !lookup( c2, site2, comps, symMap) ) return false;


					// check if these are bonds to new product molecules
					string::size_type PPpos1 = site1.find("_PP"); string::size_type PPpos2 = site2.find("_PP");
					// if either is a new molecule, set the flag so that we use the special
					// newMoleculeBinding transform instead of the standard transform.
					bool isNewMoleculeBond = false;
					if(PPpos1!=string::npos || PPpos2!=string::npos) {
						isNewMoleculeBond = true;
					}


					// Check if this is binding a population (illegal!)
					if (    c1->t->getMoleculeType()->isPopulationType()
						 || c2->t->getMoleculeType()->isPopulationType() )
					{
						cerr << "Attempt to AddBond at site on a population type molecule in ReactionClass: '"
						     << rxnName << "'. Quitting." << endl;
						return false;
					}

					//Make sure we only block binding on the same complex if they were on separate reactants
					//if this is an internal binding, then we have to allow it, even if we have the flag
					//that blocks same complex binding...

					// Comment about binding to new product molecules
					// 1) Binding two new molecules:
					// 2) Binding a new molecule and an existing molecule:

					int underScore1 = site1.find_first_of("_");
					int underScore2 = site2.find_first_of("_");

					string reactantNum1 = site1.substr( 0, site1.find_first_of("_",underScore1+1) );
					string reactantNum2 = site2.substr( 0, site2.find_first_of("_",underScore2+1) );

					// Handling inter- and intra-complex binding is now part of a general procedure
					//  for handling reaction molecularity  --Justin, 4Mar2011

					// Add binding transform
					if(isNewMoleculeBond) {
						if ( !ts->addNewMoleculeBindingTransform( c1->t, c1->symPermutationName, c2->t, c2->symPermutationName) )
							return false;
					} else {
						if ( !ts->addBindingTransform( c1->t, c1->symPermutationName, c2->t, c2->symPermutationName) )
							return false;
						// Capture binding sites for Arrhenius rule expansion
						addBondSite1 = c1->symPermutationName;
						addBondSite2 = c2->symPermutationName;
						addBondSite1Id = site1;
						addBondSite2Id = site2;
						addBondType1 = c1->t->getMoleculeType();
						addBondType2 = c2->t->getMoleculeType();
					}

					if (verbose)
					{
						cout << "\t\t\t***Identified binding of site: " << c1->t->getMoleculeTypeName()
						     << "(" << c1->symPermutationName << ")" << " to site " << c2->t->getMoleculeTypeName()
						     << "(" << c2->symPermutationName << ")" << endl;
						if(isNewMoleculeBond)
							cout << "\t\t\t   (this bond connects a new molecule that was synthesized by this rule)" << endl;
					}
				}


				//Next extract out compartment changes or transport operations
				TiXmlElement *pChangeCompartment;
				for ( pChangeCompartment = pListOfOperations->FirstChildElement("ChangeCompartment");
						pChangeCompartment != 0;  pChangeCompartment = pChangeCompartment->NextSiblingElement("ChangeCompartment") )
				{
					string id, destination;
					if( !pChangeCompartment->Attribute("id") || !pChangeCompartment->Attribute("destination") )
					{
						cerr << "A specified ChangeCompartment operation in ReactionClass: '" << rxnName << "' does not\n"
						     << "have a valid id or destination attribute.  Quitting." << endl;
						return false;
					}
					else
					{
						id = pChangeCompartment->Attribute("id");
						destination = pChangeCompartment->Attribute("destination");
					}

					bool moveConnected = false;
					if (pChangeCompartment->Attribute("moveConnected")) {
						string mcVal = pChangeCompartment->Attribute("moveConnected");
						moveConnected = (mcVal == "1" || mcVal == "true" || mcVal == "True");
					}

					bool flipOrientation = false;
					if (pChangeCompartment->Attribute("flipOrientation")) {
						string foVal = pChangeCompartment->Attribute("flipOrientation");
						flipOrientation = (foVal == "1" || foVal == "true" || foVal == "True");
					}

					Compartment *sourceComp = NULL;
					if (pChangeCompartment->Attribute("source")) {
						string sourceId = pChangeCompartment->Attribute("source");
						sourceComp = s->getCompartment(sourceId);
						if (!sourceComp) {
							cerr << "A specified ChangeCompartment operation in ReactionClass: '" << rxnName << "' refers to\n"
							     << "unknown source compartment: " << sourceId << ". Quitting." << endl;
							return false;
						}
					}

					bool isSpeciesTransport = (reactantIndexMap.find(id) != reactantIndexMap.end());

					component *c;
					if ( !lookup(c, id, comps, symMap) ) return false;

					Compartment *comp = s->getCompartment(destination);
					if ( !comp ) {
						cerr << "A specified ChangeCompartment operation in ReactionClass: '" << rxnName << "' refers to\n"
						     << "unknown compartment: " << destination << ". Quitting." << endl;
						return false;
					}

					if ( !ts->addMoveTransform(c->t, comp, moveConnected,
							isSpeciesTransport, sourceComp, flipOrientation, s) ) return false;

					if (verbose)
					{
						cout << "\t\t\t***Identified compartment change of molecule: " << c->t->getMoleculeTypeName()
						     << " to compartment: " << destination;
						if (moveConnected) cout << " (with MoveConnected)";
						cout << endl;
					}
				}


				//Next extract out anything that is destroyed
				TiXmlElement *pDelete;
				for ( pDelete = pListOfOperations->FirstChildElement("Delete");
						pDelete != 0;  pDelete = pDelete->NextSiblingElement("Delete") )
				{
					//Make sure all the information about the state change is here
					string id,delMolKeyword;
					if(!pDelete->Attribute("id") || !pDelete->Attribute("DeleteMolecules")) {
						cerr<<"A specified delete operation in ReactionClass: '"+rxnName+"' does not "<<endl;
						cerr<<"have a valid id attribute or a DeleteMolecules attribute.  Quitting."<<endl;
						return false;
					} else {
						try {
							id = pDelete->Attribute("id");
							delMolKeyword = pDelete->Attribute("DeleteMolecules");


							//Here we can check if we are referencing a Molecule for deletion (As opposed to
							//the entire complex)
							int M_position = id.find_first_of("M");
							if(M_position>=0) {
								if(verbose) {
									cout<<"\t\t\t***Identified deletion of a molecule: "+id<<". ";
									if(delMolKeyword.compare("0")==0) {
										cout<<"\n\t\t\t\tDeleteMolecules keyword is turned off."<<endl;
									} else {
										cout<<"\n\t\t\t\tDeleteMolecules keyword is turned on, so only this specific molecule will be removed."<<endl;
									}
								}


								//Pointing to just a single molecule, so retrieve that molecule
								component c = comps.find(id)->second;

								if(delMolKeyword.compare("0")==0) {
									//Pointing to a single molecule, no DeleteMolecules keyword, so delete it conditional
									cout<<"No delete molecule keyword, so delete this molecule, conditional on"
											"the fact that it cannot create multiple additional species."<<endl;

									//Give a warning, because the behavior of this function is very strange indeed!!!
									cerr<<"\nERROR!  You created a reaction ("+rxnName+") that deletes a molecule, but you did not use"<<endl;
									cerr<<"the 'DeleteMolecules' keyword.  Thus, conforming with BNGL specification, this rule will not"<<endl;
									cerr<<"delete the molecule IF the deletion creates two disjoint species that are no longer connected."<<endl;
									cerr<<"NFsim doesn't believe in this weird behavior, so NFsim enforces the use of the DeleteMolecules "<<endl;
									cerr<<"keyword in such situations, as in this rule.  So go update your rule now.\n"<<endl;
									return false;

									if ( c.mt->isPopulationType() )
									{
										if(!ts->addDeleteMolecule(c.t,TransformationFactory::DECREMENT_POPULATION)) return false;
									}
									else
									{
										if(!ts->addDeleteMolecule(c.t,TransformationFactory::DELETE_MOLECULES_NO_KEYWORD)) return false;
									}
								} else {
									//Pointing to a single molecule, DeleteMolecules keyword is on, so delete it regardless
									//	" that are being pointed to..."<<endl;
									if ( c.t->getMoleculeType()->isPopulationType() )
									{
										if(!ts->addDecrementPopulation(c.t)) return false;
									}
									else
									{
										if(!ts->addDeleteMolecule(c.t,TransformationFactory::DELETE_MOLECULES)) return false;
										// What the rule says about the molecules this one was holding.
										if(!recordSurvivorsOfDeletedMolecule(pRxnRule, id, ts, comps)) return false;
									}
								}
							}

							else if(comps.find(id)!=comps.end()) {
								if(verbose) {
									cout<<"\t\t\t***Identified deletion of the complete pattern: "+id<<". ";
									if(delMolKeyword.compare("0")==0) {
										cout<<"\n\t\t\t\tDeleteMolecules keyword is turned off, so the full species will be removed."<<endl;
									} else {
										cout<<"\n\t\t\t\tDeleteMolecules keyword is turned on, so only the molecules in the pattern will be removed."<<endl;
									}
								}

								// get component
								component c = comps.find(id)->second;
								if(delMolKeyword.compare("0")==0) {
									//Pointing to the whole complex, no DeleteMolecules keyword, so delete it all!
									component c = comps.find(id)->second;
									if ( c.t->getMoleculeType()->isPopulationType() )
									{   // we're dealing with a population here, create a decrement population transform
										if(!ts->addDecrementPopulation(c.t)) return false;
									}
									else
									{	// we're dealing with a particle here, create regular delete transform
										if(!ts->addDeleteMolecule(c.t,TransformationFactory::COMPLETE_SPECIES_REMOVAL)) return false;
									}
								}
								else
								{
									//Pointing to the whole complex, DeleteMolecules keyword is turned on.  According to
									//BNGL logic, this will only delete the molecule(s) specified in the pattern, and not
									//the entire species.  Fortunately, BNG should detect that the keyword is on, and pass
									//deletion of individual molecules, not of the entire species.  so if we get here, then
									//there was an error in BNG!!

									cerr<<"\nERROR!  You created a reaction ("+rxnName+") that deletes a molecule, and you did use"<<endl;
									cerr<<"the 'DeleteMolecules' keyword.  Unfortunately, BNG provided NFsim with information about"<<endl;
									cerr<<"deleting an entire species.  This error should never happen, but if it does, contact us"<<endl;
									cerr<<"through the NFsim or BioNetGen websites to report this error.  "<<endl;

									return false;
								}




							} else {
								cerr<<"Error in adding an delete molecule operation in ReactionClass: '"+rxnName+"'."<<endl;

								cerr<<"Invalid read!  Looking for "<<id<<" but could not find it!"<<endl;
								exit(1);
							}

						} catch (exception& e) {
							cerr<<"Error in adding an delete molecule operation in ReactionClass: '"+rxnName+"'."<<endl;
							cerr<<"It seems that I couldn't find the molecule to delete that you are refering to. (I was looking for ID: "<<pDelete->Attribute("id")<<endl;
							return false;
						}
					}

				}


				// For a rule with several product patterns, place its molecules in
				// them, for the product-side checks.
				if (!placeProductPatterns(pRxnRule, reactants, ts)) return false;

				// Parse ListOfExcludeProducts and ListOfIncludeProducts now that
				// all operations and reactant mappings are registered, anchoring
				// each filter to the product pattern named by its id (either a
				// ProductPattern/@id such as "RR1_PP1" or a 1-based index).
				if (pRxnRule->FirstChildElement("ListOfExcludeProducts") != 0 ||
				    pRxnRule->FirstChildElement("ListOfIncludeProducts") != 0)
				{
					vector<TiXmlElement *> productPatternElems;
					map<string, int> productIndexMap;
					TiXmlElement *pLPP = pRxnRule->FirstChildElement("ListOfProductPatterns");
					if (pLPP != 0) {
						for (TiXmlElement *pp = pLPP->FirstChildElement("ProductPattern");
						     pp != 0; pp = pp->NextSiblingElement("ProductPattern")) {
							int idx = (int)productPatternElems.size();
							productPatternElems.push_back(pp);
							if (pp->Attribute("id")) {
								productIndexMap[pp->Attribute("id")] = idx;
							}
						}
					}
					map<string, string> targetToSourceMol;
					TiXmlElement *pMapElem = pRxnRule->FirstChildElement("Map");
					if (pMapElem != 0) {
						for (TiXmlElement *pItem = pMapElem->FirstChildElement("MapItem");
						     pItem != 0; pItem = pItem->NextSiblingElement("MapItem")) {
							const char *src = pItem->Attribute("sourceID");
							const char *dst = pItem->Attribute("targetID");
							if (src && dst) targetToSourceMol[dst] = src;
						}
					}

					auto resolveProductIndex = [&](const string &productId, const char *tagName, int &outIdx) -> bool {
						auto it = productIndexMap.find(productId);
						if (it != productIndexMap.end()) {
							outIdx = it->second;
							return true;
						}
						try {
							size_t pos = 0;
							int oneBased = stoi(productId, &pos);
							if (pos == productId.size() && oneBased >= 1 &&
							    (size_t)(oneBased - 1) < productPatternElems.size()) {
								outIdx = oneBased - 1;
								return true;
							}
						} catch (...) {}
						cerr << "Error:: " << tagName << " id '" << productId
						     << "' is not a valid product pattern in reaction " << rxnName << endl;
						return false;
					};

					auto findProductAnchor = [&](int productIndex,
					                             bool &anchorIsAdded, int &anchorAddIndex,
					                             TemplateMolecule *&anchorTemplate) {
						anchorIsAdded = false;
						anchorAddIndex = -1;
						anchorTemplate = 0;
						if (productIndex < 0 || (size_t)productIndex >= productPatternElems.size()) return;
						TiXmlElement *pp = productPatternElems[(size_t)productIndex];
						TiXmlElement *pMols = pp ? pp->FirstChildElement("ListOfMolecules") : 0;
						TemplateMolecule *fallbackTemplate = 0;
						for (TiXmlElement *pm = pMols ? pMols->FirstChildElement("Molecule") : 0;
						     pm != 0; pm = pm->NextSiblingElement("Molecule")) {
							const char *molId = pm->Attribute("id");
							if (!molId) continue;
							auto mit = targetToSourceMol.find(molId);
							if (mit != targetToSourceMol.end()) {
								auto rit = reactants.find(mit->second);
								if (rit != reactants.end() && rit->second != 0) {
									if (rit->second->getN_mapGenerators() > 0) {
										anchorTemplate = rit->second;
										return;
									}
									if (fallbackTemplate == 0) fallbackTemplate = rit->second;
								}
							}
						}
						if (fallbackTemplate != 0) {
							anchorTemplate = fallbackTemplate;
							return;
						}
						// Otherwise look for a newly created molecule in this product pattern.
						for (unsigned int ai = 0; ai < addedProductPatterns.size(); ++ai) {
							if (pp->Attribute("id") && addedProductPatterns[ai] == pp->Attribute("id")) {
								anchorIsAdded = true;
								anchorAddIndex = (int)ai;
								return;
							}
						}
						if (pMols != 0) {
							for (TiXmlElement *pm = pMols->FirstChildElement("Molecule");
							     pm != 0; pm = pm->NextSiblingElement("Molecule")) {
								const char *molId = pm->Attribute("id");
								if (!molId) continue;
								for (unsigned int ai = 0; ai < addedProductPatterns.size(); ++ai) {
									if (addedProductPatterns[ai] == molId) {
										anchorIsAdded = true;
										anchorAddIndex = (int)ai;
										return;
									}
								}
							}
						}
					};

					const char *prodFilterTags[2] = { "ListOfExcludeProducts", "ListOfIncludeProducts" };
					int nextClauseId = 1;
					for (int tagIdx = 0; tagIdx < 2; ++tagIdx) {
						const bool isExclude = (tagIdx == 0);
						const char *tagName = prodFilterTags[tagIdx];
						for (TiXmlElement *pFilter = pRxnRule->FirstChildElement(tagName);
						     pFilter != 0; pFilter = pFilter->NextSiblingElement(tagName))
						{
							if (!pFilter->Attribute("id")) {
								cerr << "Error:: " << tagName << " in " << rxnName << " has no id attribute!" << endl;
								return false;
							}
							int productIndex = -1;
							if (!resolveProductIndex(pFilter->Attribute("id"), tagName, productIndex)) {
								return false;
							}
							bool anchorIsAdded = false;
							int anchorAddIndex = -1;
							TemplateMolecule *anchorTemplate = 0;
							findProductAnchor(productIndex, anchorIsAdded, anchorAddIndex, anchorTemplate);
							int clauseId = nextClauseId++;

							for (TiXmlElement *pPat = pFilter->FirstChildElement("Pattern");
							     pPat != 0; pPat = pPat->NextSiblingElement("Pattern")) {
								string patternId = pPat->Attribute("id") ? pPat->Attribute("id") : "";
								TiXmlElement *pListOfMols = pPat->FirstChildElement("ListOfMolecules");
								if (pListOfMols) {
									map<string, component> dummyComps, dummySymMap;
									map<string, TemplateMolecule*> dummyTemplates;
									TemplateMolecule *tm = readPattern(pListOfMols, s, parameter, allowedStates, patternId, dummyTemplates, dummyComps, dummySymMap, verbose, suggestedTraversalLimit);
									if (tm != NULL) {
										if (isExclude) {
											ts->addExcludeProduct(productIndex, clauseId, tm, dummyTemplates,
											                      anchorIsAdded, anchorAddIndex, anchorTemplate);
										} else {
											ts->addIncludeProduct(productIndex, clauseId, tm, dummyTemplates,
											                      anchorIsAdded, anchorAddIndex, anchorTemplate);
										}
									} else {
										cerr << "Error reading pattern for " << tagName << " in reaction " << rxnName << endl;
										return false;
									}
								}
							}
						}
					}
				}


				///////////////////////////////////////////////////////////////////////////////////////////////////////////////////
				// With the transforations now set, Let's actually create the reaction (remember to finalize the TransformationSet!
				//We can't finalize the transformation set here anymore! we have to do it just before we create
				//the reaction because we still have to add function pointers!!
				//ts->finalize();
				ReactionClass *r = 0;
				bool totalRateFlag=false;

				double volumeConversion = 1.0;
				Compartment *productComp = NULL;
				if (ts->getNreactants() == 0) {
					// Determine the species compartment of each ProductPattern,
					// matching BioNetGen's Rxn.pm zero-order unit conversion
					// (RuleWorld/nfsim#185): if all products share one compartment,
					// scale by its size alone (without NumberPerQuantityUnit); if
					// products span multiple compartments, warn and apply no factor.
					vector<Compartment *> productPatternComps;
					if (pListOfProductPatterns) {
						for (TiXmlElement *pProd = pListOfProductPatterns->FirstChildElement("ProductPattern");
								pProd != 0; pProd = pProd->NextSiblingElement("ProductPattern")) {
							TiXmlElement *pListOfMols = pProd->FirstChildElement("ListOfMolecules");
							if (!pListOfMols) continue;
							bool hasRealMolecule = false;
							Compartment *patternSpComp = NULL;
							if (pProd->Attribute("compartment")) {
								patternSpComp = s->getCompartment(pProd->Attribute("compartment"));
							}
							for (TiXmlElement *pMol = pListOfMols->FirstChildElement("Molecule");
									pMol != 0; pMol = pMol->NextSiblingElement("Molecule")) {
								string mName = pMol->Attribute("name") ? pMol->Attribute("name") : "";
								if (mName == "Null" || mName == "NULL" || mName == "null" ||
										mName == "Trash" || mName == "TRASH" || mName == "trash") {
									continue;
								}
								hasRealMolecule = true;
								if (pMol->Attribute("compartment")) {
									Compartment *mc = s->getCompartment(pMol->Attribute("compartment"));
									if (mc != NULL && (patternSpComp == NULL ||
											mc->getSpatialDimensions() < patternSpComp->getSpatialDimensions())) {
										patternSpComp = mc;
									}
								}
							}
							if (hasRealMolecule && patternSpComp != NULL) {
								productPatternComps.push_back(patternSpComp);
							}
						}
					}

					if (!productPatternComps.empty()) {
						bool allSame = true;
						for (size_t i = 1; i < productPatternComps.size(); ++i) {
							if (productPatternComps[i] != productPatternComps[0]) {
								allSame = false;
								break;
							}
						}
						if (allSame) {
							productComp = productPatternComps[0];
							volumeConversion = productComp->getSize();
						} else {
							cerr << "Warning: ReactionRule '" << rxnName
							     << "' synthesizes products in multiple compartments; "
							     << "applying no volume scaling factor (matching BioNetGen)." << endl;
						}
					}
				}

				///////////////////////////////////////////////////////////////////////////////////////////////////////////////////
				//  Read in the rate law for this reaction
				TiXmlElement *pRateLaw = pRxnRule->FirstChildElement("RateLaw");
				if(!pRateLaw){
					cerr<<"!!Error:: ReactionRule "<<rxnName<<" contains no rate law specification!"<<endl;
					return false;
				}

				if( !pRateLaw->Attribute("totalrate") ) {
					cerr<<"\n!!Error! This XML file was generated using an older version of BioNetGen that does not support the 'TotalRate' convention!"<<endl;
					cerr<<"You should upgrade your BioNetGen distribution now, or download the latest NFsim package, and regenerate this XML file."<<endl;
				} else {
					try {
						int rf = NFutil::convertToInt(pRateLaw->Attribute("totalrate"));
						if(rf>0) totalRateFlag=true;
						if(verbose) cout<<"\t\t\tTotal rate flag = "<<totalRateFlag<<endl;
					} catch (std::runtime_error &e1) {
						//cerr<<e1.what()<<endl;
						cerr<<"Error!! totalrate flag for ReactionRule "<<rxnName<<" was not set properly.  quitting."<<endl;
						exit(1);
					}
				}

				if(!pRateLaw->Attribute("id") || !pRateLaw->Attribute("type")) {
					cerr<<"!!Error:: ReactionRule "<<rxnName<<" rate law specification: cannot read 'id' or 'type' attribute!"<<endl;
						return false;
				}
				else {
					string rateLawName = pRateLaw->Attribute("id");
					string rateLawType = pRateLaw->Attribute("type");

					if(verbose) cout<<"\t\t\tRate Law for Reaction is: "<<rateLawType<<endl;

					// BioNetGen does not define TotalRate semantics for these rate laws.
					// Reject them here instead of silently running a different propensity
					// from the one requested by the XML (issue #91).
					if (totalRateFlag && (rateLawType == "Arrhenius" ||
							 rateLawType == "MM" || rateLawType == "Sat")) {
						cerr << "Error!! TotalRate keyword is not compatible with "
							 << rateLawType << " type RateLaw for ReactionRule "
							 << rxnName << "." << endl;
						delete ts;
						return false;
					}

					if(rateLawType=="Arrhenius")
					{
						// Energy-based rule: expand into multiple BasicRxnClass instances
						// using the Sekar rule expansion algorithm.
						//
						ts->finalize();

						// Read the activation energy (Ea0) from the rate constant
						TiXmlElement *pListOfRateConstants = pRateLaw->FirstChildElement("ListOfRateConstants");
						if(!pListOfRateConstants) {
							cerr << "Arrhenius rule " << rxnName << " has no ListOfRateConstants!" << endl;
							return false;
						}
						TiXmlElement *pRateConstant = pListOfRateConstants->FirstChildElement("RateConstant");
						if(!pRateConstant) {
							cerr << "Arrhenius rule " << rxnName << " has no valid RateConstant!" << endl;
							return false;
						}
						// BNG2 Arrhenius format: [0]=phi (prefactor), [1]=Ea0 (activation energy)
						string phi_v_str = pRateConstant->Attribute("value");
						double rule_phi = 1.0;
						try { rule_phi = NFinput::evaluateEnergyExpression(phi_v_str, parameter); }
						catch (...) {
							cerr << "Cannot resolve phi parameter '" << phi_v_str
							     << "' for Arrhenius rule " << rxnName << endl;
							delete ts;
							return false;
						}

						TiXmlElement *pRateConstant2 = pRateConstant->NextSiblingElement("RateConstant");
						if (!pRateConstant2 || !pRateConstant2->Attribute("value")) {
							cerr << "Arrhenius rule " << rxnName << " missing second (Ea0) RateConstant!" << endl;
							delete ts;
							return false;
						}
						string rateValue = pRateConstant2->Attribute("value");
						double Ea0 = 0;
						try { Ea0 = NFinput::evaluateEnergyExpression(rateValue, parameter); }
						catch (...) {
							cerr << "Cannot resolve Ea0 parameter '" << rateValue
							     << "' for Arrhenius rule " << rxnName << endl;
							delete ts;
							return false;
						}


						TiXmlElement *firstOperation = pListOfOperations->FirstChildElement();
						if (!firstOperation || firstOperation->NextSiblingElement()) {
							cerr << "Arrhenius rule " << rxnName
							     << " must contain exactly one supported reaction-center operation." << endl;
							delete ts;
							return false;
						}

						// Reactions the expansion adds start here; the rule's reactant
						// filters and {MatchOnce} flags are carried onto them below (#196).
						const int firstExpandedReaction = s->getNumOfReactions();
						ArrheniusRuleContext xmlRuleCtx;
						xmlRuleCtx.phiExpr = [s, phi_v_str]() -> double {
							map<string, double> params = s->getParameterMap();
							return NFinput::evaluateEnergyExpression(phi_v_str, params);
						};
						xmlRuleCtx.ea0Expr = [s, rateValue]() -> double {
							map<string, double> params = s->getParameterMap();
							return NFinput::evaluateEnergyExpression(rateValue, params);
						};

						auto baseEnergyCompName = [](MoleculeType *mt, const string &compName) -> string {
							if (!mt || compName.empty()) return compName;
							try {
								int cIdx = mt->getCompIndexFromName(compName);
								if (mt->isEquivalentComponent(cIdx)) {
									return mt->getEquivalenceClassComponentNameFromComponentIndex(cIdx);
								}
							} catch (...) {}
							return compName;
						};

						// Preserve rule-level reactant context (states, free sites, !+ wildcards,
						// compartments, and 1-hop spectator bonds) across Arrhenius expansion,
						// failing closed on unsupported multi-hop/cyclic spectator topologies.
						auto populateXmlArrheniusContext = [&](
								const std::set<string> &centerCompIds,
								const std::map<string, int> &centerCompIdToSlot,
								const std::map<int, string> &centerRuntimeBySlot) -> bool {
							TiXmlElement *pRPs = pRxnRule->FirstChildElement("ListOfReactantPatterns");
							if (!pRPs) return true;

							// bngsim: whether the model can ever bind a site, built on
							// first use (see sitesThatCanBind()); a model element that
							// cannot be found counts every site as one that can bind.
							std::set<std::pair<string, string> > canBindSites;
							bool canBindKnown = false, modelFound = false;
							auto siteCanBind = [&](const string &molName, const string &compName) {
								if (!canBindKnown) {
									TiXmlNode *list = pRxnRule->Parent();
									TiXmlNode *model = list ? list->Parent() : nullptr;
									TiXmlElement *pModelEl = model ? model->ToElement() : nullptr;
									modelFound = pModelEl != nullptr;
									if (modelFound) canBindSites = NFinput::sitesThatCanBind(pModelEl);
									canBindKnown = true;
								}
								return !modelFound || canBindSites.count(make_pair(molName, compName)) != 0;
							};

							struct XmlCompRec {
								string id;
								string name;
								string state;
								string numBonds;
							};
							struct XmlMolRec {
								string id;
								string name;
								string compartment;
								int rpIdx;
								vector<XmlCompRec> comps;
							};

							vector<XmlMolRec> allMols;
							map<string, int> molIdToIdx;
							map<string, pair<int, int> > compIdToMolComp;
							vector<pair<pair<int, int>, pair<int, int> > > allBonds;

							int rpIdx = 0;
							for (TiXmlElement *pRP = pRPs->FirstChildElement("ReactantPattern");
									pRP != 0; pRP = pRP->NextSiblingElement("ReactantPattern"), ++rpIdx) {
								string rpComp = pRP->Attribute("compartment") ? pRP->Attribute("compartment") : "";
								TiXmlElement *pMols = pRP->FirstChildElement("ListOfMolecules");
								if (pMols) {
									for (TiXmlElement *pMol = pMols->FirstChildElement("Molecule");
											pMol != 0; pMol = pMol->NextSiblingElement("Molecule")) {
										XmlMolRec mr;
										mr.id = pMol->Attribute("id") ? pMol->Attribute("id") : "";
										mr.name = pMol->Attribute("name") ? pMol->Attribute("name") : "";
										mr.compartment = pMol->Attribute("compartment")
											? pMol->Attribute("compartment") : rpComp;
										mr.rpIdx = rpIdx;
										int mIdx = static_cast<int>(allMols.size());
										molIdToIdx[mr.id] = mIdx;
										TiXmlElement *pComps = pMol->FirstChildElement("ListOfComponents");
										if (pComps) {
											for (TiXmlElement *pComp = pComps->FirstChildElement("Component");
													pComp != 0; pComp = pComp->NextSiblingElement("Component")) {
												XmlCompRec cr;
												cr.id = pComp->Attribute("id") ? pComp->Attribute("id") : "";
												cr.name = pComp->Attribute("name") ? pComp->Attribute("name") : "";
												cr.state = pComp->Attribute("state") ? pComp->Attribute("state") : "";
												cr.numBonds = pComp->Attribute("numberOfBonds") ? pComp->Attribute("numberOfBonds") : "?";
												int cIdx = static_cast<int>(mr.comps.size());
												compIdToMolComp[cr.id] = make_pair(mIdx, cIdx);
												mr.comps.push_back(cr);
											}
										}
										allMols.push_back(mr);
									}
								}
								TiXmlElement *pBonds = pRP->FirstChildElement("ListOfBonds");
								if (pBonds) {
									for (TiXmlElement *pBond = pBonds->FirstChildElement("Bond");
											pBond != 0; pBond = pBond->NextSiblingElement("Bond")) {
										string s1 = pBond->Attribute("site1") ? pBond->Attribute("site1") : "";
										string s2 = pBond->Attribute("site2") ? pBond->Attribute("site2") : "";
										if (compIdToMolComp.count(s1) && compIdToMolComp.count(s2)) {
											allBonds.push_back(make_pair(compIdToMolComp[s1], compIdToMolComp[s2]));
										}
									}
								}
							}

							// Map each reaction-center XML molecule index to its reactant slot (0 or 1).
							map<int, int> molIdxToSlot;
							for (const auto &kv : centerCompIdToSlot) {
								auto it = compIdToMolComp.find(kv.first);
								if (it == compIdToMolComp.end()) return false;
								molIdxToSlot[it->second.first] = kv.second;
							}

							// Index bonds by (molIdx, compIdx) and verify 1-hop acyclic spectator structure.
							map<pair<int, int>, pair<int, int> > bondPartnerBySite;
							vector<int> spectatorDegree(allMols.size(), 0);
							for (const auto &b : allBonds) {
								const int m1 = b.first.first, c1 = b.first.second;
								const int m2 = b.second.first, c2 = b.second.second;
								const string &id1 = allMols[m1].comps[c1].id;
								const string &id2 = allMols[m2].comps[c2].id;
								const bool isCenterBond = (centerCompIds.count(id1) && centerCompIds.count(id2));
								if (isCenterBond) continue;
								const bool in1 = (molIdxToSlot.count(m1) != 0);
								const bool in2 = (molIdxToSlot.count(m2) != 0);
								if ((in1 && in2) || (!in1 && !in2)) {
									cerr << "Arrhenius rule " << rxnName
									     << " has cyclic or multi-hop reactant context unsupported by expansion." << endl;
									return false;
								}
								bondPartnerBySite[make_pair(m1, c1)] = make_pair(m2, c2);
								bondPartnerBySite[make_pair(m2, c2)] = make_pair(m1, c1);
								if (!in1) spectatorDegree[m1]++;
								if (!in2) spectatorDegree[m2]++;
							}

							for (int mIdx = 0; mIdx < static_cast<int>(allMols.size()); ++mIdx) {
								if (molIdxToSlot.count(mIdx) != 0) continue;
								if (spectatorDegree[mIdx] != 1) {
									cerr << "Arrhenius rule " << rxnName
									     << " has disconnected or cyclic spectator molecule unsupported by expansion." << endl;
									return false;
								}
								for (int cIdx = 0; cIdx < static_cast<int>(allMols[mIdx].comps.size()); ++cIdx) {
									const auto &cr = allMols[mIdx].comps[cIdx];
									if (bondPartnerBySite.count(make_pair(mIdx, cIdx)) != 0) continue;
									if (cr.numBonds == "+" || (cr.numBonds == "0" && cr.state.empty())) {
										cerr << "Arrhenius rule " << rxnName
										     << " has bond/unbound constraint on spectator molecule unsupported by expansion." << endl;
										return false;
									}
									// bngsim: C(a!1,y~P) asks for y in state P and free;
									// a spectator's sites reach the expanded rule only as
									// partner states, which drop "free".  At a site nothing
									// can bind, "free" always holds and there is nothing to drop.
									if (cr.numBonds == "0" && siteCanBind(allMols[mIdx].name, cr.name)) {
										cerr << "Arrhenius rule " << rxnName
										     << " writes site " << allMols[mIdx].name << "." << cr.name
										     << " of a spectator molecule with a state and unbound; the"
										     << " expansion can keep the state but not the unbound"
										     << " requirement (write " << cr.name << "~" << cr.state
										     << "!? if a bond there does not matter)." << endl;
										return false;
									}
								}
							}

							for (const auto &kv : molIdxToSlot) {
								const int mIdx = kv.first;
								const int slotIdx = kv.second;
								const XmlMolRec &mr = allMols[mIdx];
								MoleculeType *mt = s->getMoleculeTypeByName(mr.name);
								if (!mt) return false;

								if (!mr.compartment.empty()) {
									Compartment *comp = s->getCompartment(mr.compartment);
									if (!comp) return false;
									xmlRuleCtx.reactantCompartments[slotIdx] = comp;
								}

								std::set<string> usedRuntimeSites;
								auto crtIt = centerRuntimeBySlot.find(slotIdx);
								if (crtIt != centerRuntimeBySlot.end() && !crtIt->second.empty()) {
									usedRuntimeSites.insert(crtIt->second);
								}

								for (int cIdx = 0; cIdx < static_cast<int>(mr.comps.size()); ++cIdx) {
									const XmlCompRec &cr = mr.comps[cIdx];
									const bool isCenter = (centerCompIds.count(cr.id) != 0);
									const bool requireEmpty = (cr.numBonds == "0");
									const bool requireBound = (cr.numBonds == "+");
									const bool hasState = !cr.state.empty() && cr.state != "?" && cr.state != "*";

									if (isCenter) {
										if (arrheniusStateChangeCount == 1) {
											auto bpIt = bondPartnerBySite.find(make_pair(mIdx, cIdx));
											if (bpIt != bondPartnerBySite.end()) {
												const XmlMolRec &pMol = allMols[bpIt->second.first];
												const XmlCompRec &pComp = pMol.comps[bpIt->second.second];
												ArrheniusRuleSiteConstraint sc;
												sc.reactantIdx = slotIdx;
												sc.compName = (crtIt != centerRuntimeBySlot.end() && !crtIt->second.empty())
													? crtIt->second : cr.name;
												sc.partnerType = pMol.name;
												sc.partnerComp = pComp.name;
												sc.partnerCompartment = pMol.compartment;
												for (const auto &pc : pMol.comps) {
													if (!pc.state.empty() && pc.state != "?" && pc.state != "*") {
														sc.partnerStates.emplace_back(pc.name, pc.state);
													}
												}
												xmlRuleCtx.siteConstraints.push_back(std::move(sc));
											} else if (requireEmpty || requireBound) {
												ArrheniusRuleSiteConstraint sc;
												sc.reactantIdx = slotIdx;
												sc.compName = (crtIt != centerRuntimeBySlot.end() && !crtIt->second.empty())
													? crtIt->second : cr.name;
												sc.requireEmpty = requireEmpty;
												sc.requireBound = requireBound;
												xmlRuleCtx.siteConstraints.push_back(std::move(sc));
											}
										} else if (hasState) {
											// Binding/unbinding center site also has a state constraint.
											ArrheniusRuleSiteConstraint sc;
											sc.reactantIdx = slotIdx;
											sc.compName = (crtIt != centerRuntimeBySlot.end() && !crtIt->second.empty())
												? crtIt->second : cr.name;
											sc.stateName = cr.state;
											xmlRuleCtx.siteConstraints.push_back(std::move(sc));
										}
										continue;
									}

									auto bpIt = bondPartnerBySite.find(make_pair(mIdx, cIdx));
									const bool hasExplicitBond = (bpIt != bondPartnerBySite.end());
									if (!hasState && !requireEmpty && !requireBound && !hasExplicitBond)
										continue;

									string runtimeName = cr.name;
									if (mt->isEquivalentComponent(cr.name)) {
										auto smIt = symMap.find(cr.id);
										if (smIt != symMap.end() && !smIt->second.symPermutationName.empty()) {
											runtimeName = smIt->second.symPermutationName;
										} else {
											vector<string> candidates;
											int *eqIdx = nullptr;
											int nEq = 0;
											mt->getEquivalencyClass(eqIdx, nEq, cr.name);
											for (int k = 0; k < nEq; ++k) {
												string cname = mt->getComponentName(eqIdx[k]);
												if (usedRuntimeSites.count(cname) == 0) {
													candidates.push_back(cname);
												}
											}
											if (candidates.size() != 1) {
												cerr << "Arrhenius rule " << rxnName
												     << " has ambiguous symmetric context on component '" << cr.name << "'." << endl;
												return false;
											}
											runtimeName = candidates.front();
										}
									}
									usedRuntimeSites.insert(runtimeName);

									ArrheniusRuleSiteConstraint sc;
									sc.reactantIdx = slotIdx;
									sc.compName = runtimeName;
									if (hasState) sc.stateName = cr.state;
									sc.requireEmpty = requireEmpty && !hasExplicitBond;
									sc.requireBound = requireBound && !hasExplicitBond;
									if (hasExplicitBond) {
										const XmlMolRec &pMol = allMols[bpIt->second.first];
										const XmlCompRec &pComp = pMol.comps[bpIt->second.second];
										sc.partnerType = pMol.name;
										sc.partnerComp = pComp.name;
										sc.partnerCompartment = pMol.compartment;
										for (const auto &pc : pMol.comps) {
											if (!pc.state.empty() && pc.state != "?" && pc.state != "*") {
												sc.partnerStates.emplace_back(pc.name, pc.state);
											}
										}
									}
									xmlRuleCtx.siteConstraints.push_back(std::move(sc));
								}
							}
							return true;
						};

						bool expanded = false;
						if (addBondCount == 1 && deleteBondCount == 0 &&
							arrheniusStateChangeCount == 0 &&
							string(firstOperation->Value()) == "AddBond") {
							if (ts->getNreactants() != 2 && ts->getNreactants() != 1) {
								cerr << "Arrhenius binding rule " << rxnName
								     << " must have one or two reactant patterns." << endl;
								delete ts;
								return false;
							}
							if (!addBondType1 || !addBondType2) {
								cerr << "Arrhenius binding rule " << rxnName
								     << " could not resolve binding endpoints." << endl;
								delete ts;
								return false;
							}
							xmlRuleCtx.isIntramolecularBinding = (ts->getNreactants() == 1);
							std::set<string> centerIds;
							std::map<string, int> centerIdToSlot;
							centerIds.insert(addBondSite1Id);
							centerIds.insert(addBondSite2Id);
							centerIdToSlot[addBondSite1Id] = 0;
							centerIdToSlot[addBondSite2Id] = 1;
							if (!populateXmlArrheniusContext(
									centerIds, centerIdToSlot,
									{{0, addBondSite1}, {1, addBondSite2}})) {
								delete ts;
								return false;
							}
							const string energyBind1 = baseEnergyCompName(addBondType1, addBondSite1);
							const string energyBind2 = baseEnergyCompName(addBondType2, addBondSite2);
							expanded = NFinput::createExpandedBindingReactions(
								rxnName, rule_phi, Ea0, addBondType1, addBondSite1,
								addBondType2, addBondSite2,
								s, parameter, allowedStates, blockSameComplexBinding, verbose,
								reaction_count, true, false,
								energyBind1, energyBind2, xmlRuleCtx);
						} else if (deleteBondCount == 1 && addBondCount == 0 &&
							arrheniusStateChangeCount == 0 &&
							string(firstOperation->Value()) == "DeleteBond") {
							xmlRuleCtx.separatesProducts = deleteBondSeparatesProducts;
							xmlRuleCtx.keepsProductsConnected = deleteBondKeepsProductsConnected;
							std::set<string> centerIds;
							std::map<string, int> centerIdToSlot;
							centerIds.insert(deleteBondSite1Id);
							centerIds.insert(deleteBondSite2Id);
							centerIdToSlot[deleteBondSite1Id] = 0;
							centerIdToSlot[deleteBondSite2Id] = 1;
							if (!populateXmlArrheniusContext(
									centerIds, centerIdToSlot,
									{{0, deleteBondSite1}, {1, deleteBondSite2}})) {
								delete ts;
								return false;
							}
							// The reverse half emitted for a reversible binding rule uses
							// BNG2's (1-phi) convention. A user-authored one-way
							// unbinding rule instead applies phi to its own ΔG; map it
							// through the reverse expansion's parameterization.
							if (!isPairedArrheniusUnbindingDirection(pRxnRule)) {
								rule_phi = 1.0 - rule_phi;
								if (xmlRuleCtx.phiExpr) {
									auto origPhi = xmlRuleCtx.phiExpr;
									xmlRuleCtx.phiExpr = [origPhi]() -> double { return 1.0 - origPhi(); };
								}
							}
							const string energyDel1 = baseEnergyCompName(deleteBondType1, deleteBondSite1);
							const string energyDel2 = baseEnergyCompName(deleteBondType2, deleteBondSite2);
							expanded = NFinput::createExpandedBindingReactions(
								rxnName, rule_phi, Ea0, deleteBondType1, deleteBondSite1,
								deleteBondType2, deleteBondSite2, s, parameter, allowedStates,
								blockSameComplexBinding, verbose, reaction_count, false, true,
								energyDel1, energyDel2, xmlRuleCtx);
						} else if (arrheniusStateChangeCount == 1 && addBondCount == 0 &&
							deleteBondCount == 0 &&
							string(firstOperation->Value()) == "StateChange") {
							std::set<string> centerIds;
							std::map<string, int> centerIdToSlot;
							centerIds.insert(arrheniusStateSiteId);
							centerIdToSlot[arrheniusStateSiteId] = 0;
							if (!populateXmlArrheniusContext(
									centerIds, centerIdToSlot,
									{{0, arrheniusStateComponent}})) {
								delete ts;
								return false;
							}
							if (isReverseArrheniusStateDirection(pRxnRule)) {
								rule_phi = 1.0 - rule_phi;
								if (xmlRuleCtx.phiExpr) {
									auto origPhi = xmlRuleCtx.phiExpr;
									xmlRuleCtx.phiExpr = [origPhi]() -> double { return 1.0 - origPhi(); };
								}
							}
							const string energyComp = baseEnergyCompName(arrheniusStateMolecule, arrheniusStateComponent);
							expanded = NFinput::createExpandedStateChangeReactions(
								rxnName, rule_phi, Ea0, arrheniusStateMolecule,
								arrheniusStateComponent, arrheniusStateFrom, arrheniusStateTo,
								s, blockSameComplexBinding, verbose, reaction_count, true, false,
								energyComp, xmlRuleCtx);
						} else {
							cerr << "Arrhenius rule " << rxnName
							     << " has an unsupported or ambiguous reaction-center operation." << endl;
							delete ts;
							return false;
						}
						if (!expanded) {
							cerr << "Could not expand Arrhenius rule " << rxnName << "." << endl;
							delete ts;
							return false;
						}

						// The expansion builds each reaction from its own TransformationSet,
						// so the rule's exclude_reactants / include_reactants filters and its
						// {MatchOnce} reactants, which were read onto 'ts' and matchOnceList,
						// must be carried onto every reaction it added (#196).  An expanded
						// binding reaction orders its reactants by the AddBond sites, which
						// need not follow the rule's reactant order, so map each rule
						// reactant to its place in the expanded reactions.
						bool anyMatchOnce = false;
						for (unsigned int i = 0; i < matchOnceList.size(); i++)
							if (matchOnceList[i]) anyMatchOnce = true;
						if (anyMatchOnce || ts->hasReactantFilters()) {
							const unsigned int nRuleReactants = ts->getNreactants();
							vector <int> expandedIndexOf(nRuleReactants, -1);
							if (nRuleReactants == 1) {
								expandedIndexOf[0] = 0;
							} else if (nRuleReactants == 2 && addBondCount == 1) {
								auto reactantOfSite = [&](const string &siteId) -> int {
									for (map <string,int>::iterator it = reactantIndexMap.begin(); it != reactantIndexMap.end(); ++it) {
										const string prefix = it->first + "_";
										if (siteId.compare(0, prefix.size(), prefix) == 0) return it->second;
									}
									return -1;
								};
								int r1 = reactantOfSite(addBondSite1Id);
								int r2 = reactantOfSite(addBondSite2Id);
								if (r1 >= 0 && r2 >= 0 && r1 != r2) {
									expandedIndexOf[r1] = 0;
									expandedIndexOf[r2] = 1;
								}
							}
							for (int idx = firstExpandedReaction; idx < s->getNumOfReactions(); idx++) {
								ReactionClass *expandedRxn = s->getReaction(idx);
								bool mapped = expandedRxn->getNumOfReactants() == nRuleReactants;
								for (unsigned int r = 0; mapped && r < nRuleReactants; r++)
									if (expandedIndexOf[r] < 0) mapped = false;
								if (mapped && ts->hasReactantFilters())
									mapped = expandedRxn->getTransformationSet()->copyReactantFiltersFrom(ts, expandedIndexOf);
								if (!mapped) {
									cerr << "Arrhenius rule " << rxnName << " has reactant filters or {MatchOnce} "
									     << "that cannot be carried onto its expanded reactions." << endl;
									delete ts;
									return false;
								}
								for (unsigned int r = 0; r < nRuleReactants && r < matchOnceList.size(); r++)
									if (matchOnceList[r]) expandedRxn->setMatchOnce(expandedIndexOf[r], true);
							}
						}

						// Skip normal reaction creation -- expansion already registered all rules.
						// Deleting ts does NOT free the TemplateMolecules from the 'comps' map;
						// TransformationSet stores non-owning pointers to them.
						delete ts;
						return true;  // proceed to next reaction rule
					}
					else if(rateLawType=="Ele")
					{
						//Create the Elementary Reaction...
						ts->finalize();

						// decide if we need a basic or population reaction
						bool found_pop = false;
						for ( unsigned int ir = 0;  ir < ts->getNreactants();  ++ir )
						{
							if ( ts->getTemplateMolecule(ir)->getMoleculeType()->isPopulationType() )
							{
								found_pop = true;
								break;
							}
						}

						r = new BasicRxnClass(rxnName,0,"",ts,s);



						//Make sure that the rate constant exists
						TiXmlElement *pListOfRateConstants = pRateLaw->FirstChildElement("ListOfRateConstants");
						if(!pListOfRateConstants) {
							cerr<<"Elementry Rate Law definition for "<<rxnName<<" does not have listOfRateConstants specified!  Quiting"<<endl;
							return false;
						}
						TiXmlElement *pRateConstant = pListOfRateConstants->FirstChildElement("RateConstant");
						if(!pRateConstant) {
							cerr<<"Elementry Rate Law definition for "<<rxnName<<" does not have RateConstants specified!  Quiting"<<endl;
							return false;
						} else {

							//Get the rate constant value
							string rateValue;
							if(!pRateConstant->Attribute("value")) {
								cerr<<"Elementry Rate Law definition for "<<rxnName<<" does not have a valid RateConstant value!  Quiting"<<endl;
								return false;
							} else {
								rateValue = pRateConstant->Attribute("value");
							}

							//Try to parse it into a double value or look it up in the parameter map
							double rate=0; bool usedParam = false; string rateValueParameterName = "";
							try {
								rate = NFutil::convertToDouble(rateValue);
							} catch (std::runtime_error &e1) {
								if(parameter.find(rateValue)==parameter.end()) {
									cerr<<"Could not find parameter: "<<rateValue<<" when reading rate for rxn "<<rxnName <<". Quitting"<<endl;
									return false;
								}
								rate = parameter.find(rateValue)->second;
								usedParam = true;
								rateValueParameterName = rateValue;
							}
							if(!(rate >= 0)) {
								cerr<<"Elementary Rate Law definition for "<<rxnName<<" has a negative or non-numeric rate constant: "<<rateValue;
								if(usedParam) cerr<<" (has value: "<<rate<<")";
								cerr<<". Quitting"<<endl;
								return false;
							}
							if(verbose) {
								cout<<"\t\t\t\t...setting elementary rate to be: "<<rateValue;
								if(usedParam) cout<<" (has value: "<<rate<<")";
								cout<<endl;
							}

							r->setBaseRate(rate,rateValueParameterName);
						}

						pRateConstant = pRateConstant->NextSiblingElement("RateConstant");
						if(pRateConstant!=NULL) {
							cout<<"\n\n!!Warning:: Multiple RateConstant tags present for RateLaw definition of "<<rxnName<<"."<<endl;
							cout<<"Only the first RateConstant given will be used..."<<endl;
						}
					}
					else if(rateLawType=="Function") {

						//make sure the function has a name
						if(!pRateLaw->Attribute("name")) {
							cerr<<"!!Error:: ReactionRule "<<rxnName<<" rate law specification Function: cannot read 'name' attribute!"<<endl;
							return false;
						}
						if (refuseTimeDependentRateLaw(s, rxnName, pRateLaw->Attribute("name"))) {
							delete ts;
							return false;
						}

						//check whether or not we have any arguments to determine if we are
						//a local or global function...
						bool isGlobal = true;
						vector <string> funcArgs;
						TiXmlElement *pListOfArgs = pRateLaw->FirstChildElement("ListOfArguments");
						if(pListOfArgs) {
							TiXmlElement *pArg;
							for ( pArg = pListOfArgs->FirstChildElement("Argument"); pArg != 0; pArg = pArg->NextSiblingElement("Argument"))
							{
								if(!pArg->Attribute("id") || !pArg->Attribute("type") || !pArg->Attribute("value") ) {
									cerr<<"!!Error:: ReactionRule "<<rxnName<<" rate law specification Function: Argument tag \n";
									cerr<<"must have id, type and value attributes defined!"<<endl;
									return false;
								}
								string argId = pArg->Attribute("id");
								string argType = pArg->Attribute("type");
								string argValue = pArg->Attribute("value");
								funcArgs.push_back(argId);

								isGlobal=false;

								// Let's find out what object this argument points to..
								if ( argValue.find("_M")!=string::npos ){
									// this appears to be a molecule reference
									// ..make sure the molecule reference is good
									if( reactants.find(argValue)!=reactants.end() ) {
										// found good molecule reference!
										ts->addLocalFunctionReference(reactants.find(argValue)->second,argId,LocalFunction::MOLECULE);
										if(verbose) {cout<<"\t\t\t\tScope of tag "<< argId <<" is MOLECULE (argValue="<<argValue<<")"<<endl; }
									}
									else {
										cerr<<"!!Error:: ReactionRule "<<rxnName<<" rate law specification Function:\n"
												<<" cannot find referent "<<argId<<" for local function tag "<<argValue<<"."<<endl;
										return false;
									}
								}
								else if ( argValue.find("_RP")!=string::npos ) {
									// this appears to be a pattern ("species") reference
									// ..make sure the pattern reference is good
									if ( comps.find(argValue)!=comps.end() ) {
										// found good pattern reference!
										component c = comps.find(argValue)->second;
										ts->addLocalFunctionReference(c.t,argId,LocalFunction::SPECIES);
										if(verbose) {cout<<"\t\t\t\tScope of tag "<<argId<<" is SPECIES  (argValue="<<argValue<<")"<<endl; }
									}
									else {
										cerr<<"!!Error:: ReactionRule "<<rxnName<<" rate law specification Function:\n"
												<<" cannot find referent "<<argId<<" for local function tag "<<argValue<<"."<<endl;
										return false;
									}
								}

							}
						}


						if(isGlobal)
						{
							string functionName = pRateLaw->Attribute("name");
							s->useTimeTablesReadBy(functionName);
							GlobalFunction *gf = s->getGlobalFunctionByName(functionName);
							if(gf!=NULL) {
								ts->finalize();
								r=new FunctionalRxnClass(rxnName,gf,ts,s);
							} else {
								CompositeFunction *cf = s->getCompositeFunctionByName(functionName);
								if(cf==NULL) {
									cerr<<"When parsing reaction: '"<<rxnName<<"', could not identify function: '"<<functionName<<"' in\n";
									cerr<<"the system.  Therefore, I must abort."<<endl;
									return false;
								}
								if (refuseReactantCountBeyondRule(s, rxnName, functionName, ts)) {
									delete ts;
									return false;
								}
								ts->finalize();
								r=new FunctionalRxnClass(rxnName,cf,ts,s);
							}
						} else {
							if (totalRateFlag) {
								cerr << "Error!! TotalRate keyword is not compatible with local functions for ReactionRule "
									 << rxnName << "." << endl;
								delete ts;
								return false;
							}

							string functionName = pRateLaw->Attribute("name");
							if (refuseLocalTimeTableRateLaw(s, rxnName, functionName)) {
								delete ts;
								return false;
							}
							LocalFunction *lf = s->getLocalFunctionByName(functionName);
							if(lf!=NULL) {
								cout<<"Error!! call a local function through a composite function always!"<<endl;
								cout<<"DOR rxn should never directly call a local function."<<endl;
								exit(1);
							} else {
								if (refuseReactantCountBeyondRule(s, rxnName, functionName, ts)) {
									delete ts;
									return false;
								}

								ts->finalize();

								CompositeFunction *cf = s->getCompositeFunctionByName(functionName);

								r=new DORRxnClass(rxnName,1,"",ts,cf,funcArgs,s);
							}
						}
					}
					else if(rateLawType=="FunctionProduct") {
						if (totalRateFlag) {
							cerr << "Error!! TotalRate keyword is not compatible with local functions for ReactionRule "
								 << rxnName << "." << endl;
							delete ts;
							return false;
						}

							//make sure the function1 has a name
						if(!pRateLaw->Attribute("name1")) {
							cerr<<"!!Error:: ReactionRule "<<rxnName<<" rate law specification Function: cannot read 'name' attribute!"<<endl;
							return false;
						}

						//make sure the function2 has a name
						if(!pRateLaw->Attribute("name2")) {
							cerr<<"!!Error:: ReactionRule "<<rxnName<<" rate law specification Function: cannot read 'name' attribute!"<<endl;
							return false;
						}

						//find argument1
						vector <string> funcArgs1;
						TiXmlElement *pListOfArgs1 = pRateLaw->FirstChildElement("ListOfArguments1");
						if(pListOfArgs1)
						{
							TiXmlElement *pArg;
							for ( pArg = pListOfArgs1->FirstChildElement("Argument"); pArg != 0; pArg = pArg->NextSiblingElement("Argument"))
							{
								if(!pArg->Attribute("id") || !pArg->Attribute("type") || !pArg->Attribute("value") ) {
									cerr<<"!!Error:: ReactionRule "<<rxnName<<" rate law specification Function: Argument tag \n";
									cerr<<"must have id, type and value attributes defined!"<<endl;
									return false;
								}
								string argId = pArg->Attribute("id");
								string argType = pArg->Attribute("type");
								string argValue = pArg->Attribute("value");
								funcArgs1.push_back(argId);

								//Get the template molecule we are referring to
								//add a reference to it with the given name
								if(comps.find(argValue)!=comps.end()){
									component c = comps.find(argValue)->second;
									ts->addLocalFunctionReference(c.t,argId,LocalFunction::SPECIES);
									if(verbose) {cout<<"\t\t\t\tScope is SPECIES"<<endl; }
									//exit(1); // set all local functions to allow species scope here!!
								}

								if(reactants.find(argValue)!=reactants.end())
								{
									ts->addLocalFunctionReference(reactants.find(argValue)->second,argId,LocalFunction::MOLECULE);
									if(verbose) {cout<<"\t\t\t\tScope is MOLECULE"<<endl; }
								}
							}
						}

						//find argument2
						vector <string> funcArgs2;
						TiXmlElement *pListOfArgs2 = pRateLaw->FirstChildElement("ListOfArguments2");
						if(pListOfArgs2)
						{
							TiXmlElement *pArg;
							for ( pArg = pListOfArgs2->FirstChildElement("Argument"); pArg != 0; pArg = pArg->NextSiblingElement("Argument"))
							{
								if(!pArg->Attribute("id") || !pArg->Attribute("type") || !pArg->Attribute("value") ) {
									cerr<<"!!Error:: ReactionRule "<<rxnName<<" rate law specification Function: Argument tag \n";
									cerr<<"must have id, type and value attributes defined!"<<endl;
									return false;
								}
								string argId = pArg->Attribute("id");
								string argType = pArg->Attribute("type");
								string argValue = pArg->Attribute("value");
								funcArgs2.push_back(argId);

								//Get the template molecule we are referring to
								//add a reference to it with the given name
								if(comps.find(argValue)!=comps.end()){
									component c = comps.find(argValue)->second;
									ts->addLocalFunctionReference(c.t,argId,LocalFunction::SPECIES);
									if(verbose) {cout<<"\t\t\t\tScope is SPECIES"<<endl; }
									//exit(1); // set all local functions to allow species scope here!!
								}

								if(reactants.find(argValue)!=reactants.end())
								{
									ts->addLocalFunctionReference(reactants.find(argValue)->second,argId,LocalFunction::MOLECULE);
									if(verbose) {cout<<"\t\t\t\tScope is MOLECULE"<<endl; }
								}
							}
						}

						if ( funcArgs1.size() < 1 )
						{
							cout<<"Error!! FunctionProduct ratelaw is missing argument for function1."<<endl;
							exit(1);
						}

						if ( funcArgs2.size() < 1 )
						{
							cout<<"Error!! FunctionProduct ratelaw is missing argument for function2."<<endl;
							exit(1);
						}


						if (refuseTimeDependentRateLaw(s, rxnName, pRateLaw->Attribute("name1")) ||
							refuseTimeDependentRateLaw(s, rxnName, pRateLaw->Attribute("name2"))) {
							delete ts;
							return false;
						}
						if (refuseLocalTimeTableRateLaw(s, rxnName, pRateLaw->Attribute("name1")) ||
							refuseLocalTimeTableRateLaw(s, rxnName, pRateLaw->Attribute("name2"))) {
							delete ts;
							return false;
						}

						string functionName1 = pRateLaw->Attribute("name1");
						LocalFunction *lf1 = s->getLocalFunctionByName(functionName1);
						if(lf1 != NULL) {
							cout<<"Error!! call a local function through a composite function always!"<<endl;
							cout<<"DOR rxn should never directly call a local function."<<endl;
							exit(1);
						}

						string functionName2 = pRateLaw->Attribute("name2");
						LocalFunction *lf2 = s->getLocalFunctionByName(functionName2);
						if(lf2 != NULL) {
							cout<<"Error!! call a local function through a composite function always!"<<endl;
							cout<<"DOR rxn should never directly call a local function."<<endl;
							exit(1);
						}

						if (refuseReactantCountBeyondRule(s, rxnName, functionName1, ts) ||
							refuseReactantCountBeyondRule(s, rxnName, functionName2, ts)) {
							delete ts;
							return false;
						}
						ts->finalize();
						CompositeFunction *cf1 = s->getCompositeFunctionByName(functionName1);
						CompositeFunction *cf2 = s->getCompositeFunctionByName(functionName2);

						r=new DOR2RxnClass(rxnName,1,"",ts,cf1,cf2,funcArgs1,funcArgs2,s);

					}
					else if(rateLawType=="MM") {
						//Make sure that the rate constant exists
						TiXmlElement *pListOfRateConstants = pRateLaw->FirstChildElement("ListOfRateConstants");
						if(!pListOfRateConstants) {
							cerr<<"Michaelis-Menten Rate Law definition for "<<rxnName<<" does not have a ListOfRateConstants tag!  Quiting"<<endl;
							return false;
						} else {
							double kcat=0;
							double Km=0;
							// The parameters kcat and Km are read from, so that a
							// later setParameter reaches them.
							string kcatParameterName="";
							string KmParameterName="";

							//We should always get the catalytic rate (kcat) first!
							TiXmlElement *pRateConstant = pListOfRateConstants->FirstChildElement("RateConstant");
							if(!pRateConstant) {
								cerr<<"Michaelis-Menten Law definition for "<<rxnName<<" does not have kcat value defined!  Quiting"<<endl;
								return false;
							} else {
								//Get the rate constant value
								string kcatName;
								if(!pRateConstant->Attribute("value")) {
									cerr<<"Michaelis-Menten Rate Law definition for "<<rxnName<<" does not have a valid kcat RateConstant 'value'!  Quiting"<<endl;
									return false;
								} else {
									kcatName = pRateConstant->Attribute("value");
									bool usedParam = false;
									try {
										kcat = NFutil::convertToDouble(kcatName);
									} catch (std::runtime_error &e1) {
										if(parameter.find(kcatName)==parameter.end()) {
											cerr<<"Could not find parameter: "<<kcatName<<" when reading kcat rate for rxn "<<rxnName <<". Quitting"<<endl;
											return false;
										}
										kcat = parameter.find(kcatName)->second;
										usedParam = true;
										kcatParameterName = kcatName;
									}
									if(verbose) {
										cout<<"\t\t\t\t...setting kcat rate to be: "<<kcatName;
										if(usedParam) cout<<" (has value: "<<kcat<<")";
										cout<<endl;
									}
								}
							}

							//Now, do the same thing for the Michaelis constant (Km)
							pRateConstant = pRateConstant->NextSiblingElement("RateConstant");
							if(!pRateConstant) {
								cerr<<"Michaelis-Menten Law definition for "<<rxnName<<" does not have Km value defined!  Quiting"<<endl;
								return false;
							} else {
								//Get the rate constant value
								string KmName;
								if(!pRateConstant->Attribute("value")) {
									cerr<<"Michaelis-Menten Rate Law definition for "<<rxnName<<" does not have a valid Km RateConstant 'value'!  Quiting"<<endl;
									return false;
								} else {
									KmName = pRateConstant->Attribute("value");
									bool usedParam = false;
									try {
										Km = NFutil::convertToDouble(KmName);
									} catch (std::runtime_error &e1) {
										if(parameter.find(KmName)==parameter.end()) {
											cerr<<"Could not find parameter: "<<KmName<<" when reading Km rate for rxn "<<rxnName <<". Quitting"<<endl;
											return false;
										}
										Km = parameter.find(KmName)->second;
										usedParam = true;
										KmParameterName = KmName;
									}
									if(verbose) {
										cout<<"\t\t\t\t...setting Km rate to be: "<<KmName;
										if(usedParam) cout<<" (has value: "<<Km<<")";
										cout<<endl;
									}
								}
							}

							//Finally, we can make the actual reaction
							ts->finalize();
							r = new MMRxnClass(rxnName,kcat,Km,ts,s,kcatParameterName,KmParameterName);
							
						}
					}
					else if(rateLawType=="Sat") {
						cerr<<"!! Nfsim cannot, and will not, interpret a Rate Law of 'type': 'Sat' as BioNetGen.\n";
						cerr<<"  once could.  You should instead use a Michaelis-Menten rate law (use type 'MM')\n";
						cerr<<"  that also takes the parameters (kcat, Km) but is more accurate.\n"<<endl;
						cerr<<"  But for now, I'm aborting..."<<endl;
						return false;
					}

					////  To extend NFsim to parse more rate law types, add an extra else if clause here to catch the rate law
					////  by its name.

					else {
						// Issue #134: this used to print "Quitting." and go on, dropping
						// the rule and running the model without it.
						cerr<<"!! I cannot interpret a Rate Law of 'type': "<<rateLawType
							<<" for ReactionRule "<<rxnName<<"."<<endl;
						cerr<<"  NFsim implements the rate law types 'Ele', 'MM', 'Function' and"<<endl;
						cerr<<"  'FunctionProduct' (case sensitive), and 'Arrhenius' through energy patterns."<<endl;
						cerr<<"Quitting."<<endl;
						delete ts;
						return false;
					}
				} // end to the else statement that parses the rate law.

				if(r==0) {
					cout<<"\n!! Warning!! Unable to create a reaction for some reason!!\n\n"<<endl;
				} else {
            // Check and apply matchOnce
            bool hasMatchOnce = false;
            unsigned int matchOnceSize = matchOnceList.size();
            for (unsigned int i = 0; i < matchOnceSize; i++) {
                if (matchOnceList[i]) hasMatchOnce = true;
            }

            // ReactionClass::fire() thins a MatchOnce reactant to once per
            // complex whatever the rate law, so a local-function (DOR) rule
            // takes it as any other rule does.
            if (hasMatchOnce) {
                unsigned int nReactants = r->getNumOfReactants();
                for (unsigned int i = 0; i < nReactants; i++) {
                    if (i < matchOnceSize) {
                        r->setMatchOnce(i, matchOnceList[i]);
                    }
                }
            }

						// BNG2 anchors one reactant in the lowest-dimensional space and
						// converts each remaining reactant's concentration to counts.
						if (ts->getNreactants() > 1 && s->getNumCompartments() > 0) {
							const bool hasWildcardCompartment =
								reactantCompartments.size() != static_cast<size_t>(ts->getNreactants()) ||
								std::find(reactantCompartments.begin(), reactantCompartments.end(), static_cast<Compartment *>(NULL)) != reactantCompartments.end();
							if (hasWildcardCompartment && !s->hasStaticUnitSizedCompartments()) {
								cerr << "Error: reaction " << rxnName << " has wildcard reactant compartments; "
									 << "NFsim cannot preserve its volume-dependent rate conversion unless all "
									 << "compartments are static unit size." << endl;
								return false;
							}
							if (hasWildcardCompartment) {
								// Unit size and unit NPQU prove the rate factor is one for
								// every runtime placement admitted by this wildcard.
							} else {
							vector<Compartment *> surfaceCompartments, volumeCompartments;
							for (size_t i = 0; i < reactantCompartments.size(); ++i) {
								if (reactantCompartments[i]->getSpatialDimensions() == 2) surfaceCompartments.push_back(reactantCompartments[i]);
								else if (reactantCompartments[i]->getSpatialDimensions() == 3) volumeCompartments.push_back(reactantCompartments[i]);
								else {
									cerr << "Error: reaction " << rxnName << " uses a reactant compartment dimension "
										 << reactantCompartments[i]->getSpatialDimensions() << " unsupported for volume conversion." << endl;
									return false;
								}
							}
							vector<Compartment *> convertedCompartments;
							if (!surfaceCompartments.empty()) {
								convertedCompartments.insert(convertedCompartments.end(), surfaceCompartments.begin() + 1, surfaceCompartments.end());
								convertedCompartments.insert(convertedCompartments.end(), volumeCompartments.begin(), volumeCompartments.end());
							} else if (!volumeCompartments.empty()) {
								convertedCompartments.insert(convertedCompartments.end(), volumeCompartments.begin() + 1, volumeCompartments.end());
							}
							for (size_t i = 0; i < convertedCompartments.size(); ++i) {
								double size = convertedCompartments[i]->getSize();
								if (s->getNumberPerQuantityUnit() > 0.0) size *= s->getNumberPerQuantityUnit();
								if (!std::isfinite(size) || size <= 0.0) {
									cerr << "Error: reaction " << rxnName << " has a non-positive or non-finite compartment size." << endl;
									return false;
								}
							}
							r->setReactantVolumeCompartments(convertedCompartments);
							}
						}

						// Apply zero-order volume conversion
						if (ts->getNreactants() == 0 && productComp != NULL)
							r->applyZeroOrderVolumeScaling(productComp);
						else if (ts->getNreactants() == 0)
							r->volumeConversionFactor = volumeConversion;

					//Finally, add the completed rxn rule to the system. A rule
					//whose base rate is zero can fire only after a setParameter
					//raises it, so it is kept only when its rate is read from a
					//parameter the caller may change (one an RNF script sets).
					//Any other is left out: it would cost the upkeep of its
					//reactant lists, and a pattern such as A().B() would lift
					//the traversal limit, all for a rule that never fires.
					string rateParameterName = r->getBaseRateParameterName();
					bool keptAtZeroRate = r->getBaseRate() == 0 && !rateParameterName.empty()
							&& s->isChangeableParameter(rateParameterName);
					if (r->getBaseRate() > 0 || keptAtZeroRate) {
						s->addReaction(r);
						reaction_name_id_map[rxnName] = reaction_count;
						reaction_count++;
						if (keptAtZeroRate && verbose) {
							cout << "\nRate Law " << r->getName() << " has a zero base rate. It is kept,"
									<< " because parameter '" << rateParameterName << "' may change.\n" << endl;
						}
					} else {
						if (r->getBaseRate() == 0 && !rateParameterName.empty())
							s->addRuleLeftOutAtZeroRate(rateParameterName, r->getName());
						if (verbose) {
							cout << "\n!! Warning !! Rate Law " << r->getName() <<
									" not simulated due to zero base rate!!\n" << endl;
						}
					}
					// Add the reactant and product templates to the reaction class
					r->setAllReactantAndProductTemplates(reactants, products);
					r->setTotalRateFlag(totalRateFlag);
					r->tag();
					s->turnOnTagRxnOutput();
					// Use reaction connectivity flag
					// Set to true if given on the command line
					r->setConnectivityFlag(s->getConnectivityFlag());
					comps.clear();
				}


	return true;
}
namespace {
static bool isReverseArrheniusStateDirection(TiXmlElement *rule);

struct ArrheniusStateDirection {
	string moleculeType;
	string component;
	string fromState;
	string toState;
	string phi;
	string activationEnergy;
};

static bool getArrheniusStateDirection(TiXmlElement *rule,
		ArrheniusStateDirection &direction)
{
	TiXmlElement *operations = rule ? rule->FirstChildElement("ListOfOperations") : NULL;
	TiXmlElement *stateChange = operations ? operations->FirstChildElement("StateChange") : NULL;
	if (!stateChange || stateChange->NextSiblingElement() ||
		!stateChange->Attribute("site") || !stateChange->Attribute("finalState")) return false;

	const string siteId = stateChange->Attribute("site");
	direction.toState = stateChange->Attribute("finalState");
	TiXmlElement *reactants = rule->FirstChildElement("ListOfReactantPatterns");
	if (!reactants) return false;
	for (TiXmlElement *pattern = reactants->FirstChildElement("ReactantPattern"); pattern;
		 pattern = pattern->NextSiblingElement("ReactantPattern")) {
		TiXmlElement *molecules = pattern->FirstChildElement("ListOfMolecules");
		for (TiXmlElement *molecule = molecules ? molecules->FirstChildElement("Molecule") : NULL;
			 molecule; molecule = molecule->NextSiblingElement("Molecule")) {
			TiXmlElement *components = molecule->FirstChildElement("ListOfComponents");
			for (TiXmlElement *component = components ? components->FirstChildElement("Component") : NULL;
				 component; component = component->NextSiblingElement("Component")) {
				if (!component->Attribute("id") || siteId != component->Attribute("id")) continue;
				if (!molecule->Attribute("name") || !component->Attribute("name") ||
					!component->Attribute("state")) return false;
				direction.moleculeType = molecule->Attribute("name");
				direction.component = component->Attribute("name");
				direction.fromState = component->Attribute("state");
				goto found_source;
			}
		}
	}
	return false;

found_source:
	TiXmlElement *rateLaw = rule->FirstChildElement("RateLaw");
	if (!rateLaw || !rateLaw->Attribute("type") ||
		string(rateLaw->Attribute("type")) != "Arrhenius") return false;
	TiXmlElement *constants = rateLaw->FirstChildElement("ListOfRateConstants");
	TiXmlElement *phi = constants ? constants->FirstChildElement("RateConstant") : NULL;
	TiXmlElement *energy = phi ? phi->NextSiblingElement("RateConstant") : NULL;
	if (!phi || !energy || !phi->Attribute("value") || !energy->Attribute("value")) return false;
	direction.phi = phi->Attribute("value");
	direction.activationEnergy = energy->Attribute("value");
	return true;
}

static bool isReverseArrheniusStateDirection(TiXmlElement *rule)
{
	ArrheniusStateDirection current;
	if (!getArrheniusStateDirection(rule, current)) return false;
	TiXmlElement *list = rule->Parent() ? rule->Parent()->ToElement() : NULL;
	if (!list) return false;
	for (TiXmlElement *candidate = list->FirstChildElement("ReactionRule");
		 candidate && candidate != rule; candidate = candidate->NextSiblingElement("ReactionRule")) {
		ArrheniusStateDirection previous;
		const string reverseName = rule->Attribute("name") ? rule->Attribute("name") : "";
		const string forwardName = candidate->Attribute("name") ? candidate->Attribute("name") : "";
		if (reverseName == "_reverse_" + forwardName &&
			getArrheniusStateDirection(candidate, previous) &&
			previous.moleculeType == current.moleculeType &&
			previous.component == current.component &&
			previous.fromState == current.toState &&
			previous.toState == current.fromState &&
			previous.phi == current.phi &&
			previous.activationEnergy == current.activationEnergy)
			return true;
	}
	return false;
}

struct ArrheniusBondDirection {
	string molecule1, component1, molecule2, component2;
	string phi, activationEnergy;
};

static bool getArrheniusBondDirection(TiXmlElement *rule, const string &operation,
		ArrheniusBondDirection &direction)
{
	TiXmlElement *operations = rule ? rule->FirstChildElement("ListOfOperations") : NULL;
	TiXmlElement *bond = operations ? operations->FirstChildElement(operation.c_str()) : NULL;
	if (!bond || bond->NextSiblingElement() || !bond->Attribute("site1") || !bond->Attribute("site2")) return false;
	TiXmlElement *rateLaw = rule->FirstChildElement("RateLaw");
	if (!rateLaw || !rateLaw->Attribute("type") || string(rateLaw->Attribute("type")) != "Arrhenius") return false;
	TiXmlElement *constants = rateLaw->FirstChildElement("ListOfRateConstants");
	TiXmlElement *phi = constants ? constants->FirstChildElement("RateConstant") : NULL;
	TiXmlElement *energy = phi ? phi->NextSiblingElement("RateConstant") : NULL;
	if (!phi || !energy || !phi->Attribute("value") || !energy->Attribute("value")) return false;
	direction.phi = phi->Attribute("value");
	direction.activationEnergy = energy->Attribute("value");
	string *moleculeNames[] = {&direction.molecule1, &direction.molecule2};
	string *componentNames[] = {&direction.component1, &direction.component2};
	const char *sites[] = {bond->Attribute("site1"), bond->Attribute("site2")};
	for (int endpoint = 0; endpoint < 2; ++endpoint) {
		bool found = false;
		TiXmlElement *reactants = rule->FirstChildElement("ListOfReactantPatterns");
		for (TiXmlElement *pattern = reactants ? reactants->FirstChildElement("ReactantPattern") : NULL;
				pattern && !found; pattern = pattern->NextSiblingElement("ReactantPattern")) {
			TiXmlElement *molecules = pattern->FirstChildElement("ListOfMolecules");
			for (TiXmlElement *molecule = molecules ? molecules->FirstChildElement("Molecule") : NULL;
					molecule && !found; molecule = molecule->NextSiblingElement("Molecule")) {
				TiXmlElement *components = molecule->FirstChildElement("ListOfComponents");
				for (TiXmlElement *component = components ? components->FirstChildElement("Component") : NULL;
						component; component = component->NextSiblingElement("Component")) {
					if (component->Attribute("id") && string(sites[endpoint]) == component->Attribute("id") &&
						molecule->Attribute("name") && component->Attribute("name")) {
						*moleculeNames[endpoint] = molecule->Attribute("name");
						*componentNames[endpoint] = component->Attribute("name");
						found = true;
						break;
					}
				}
			}
		}
		if (!found) return false;
	}
	return true;
}

static bool isPairedArrheniusUnbindingDirection(TiXmlElement *rule)
{
	ArrheniusBondDirection current;
	if (!getArrheniusBondDirection(rule, "DeleteBond", current)) return false;
	TiXmlElement *list = rule->Parent() ? rule->Parent()->ToElement() : NULL;
	if (!list) return false;
	for (TiXmlElement *candidate = list->FirstChildElement("ReactionRule");
			candidate && candidate != rule; candidate = candidate->NextSiblingElement("ReactionRule")) {
		ArrheniusBondDirection previous;
		const string reverseName = rule->Attribute("name") ? rule->Attribute("name") : "";
		const string forwardName = candidate->Attribute("name") ? candidate->Attribute("name") : "";
		if (reverseName != "_reverse_" + forwardName ||
			!getArrheniusBondDirection(candidate, "AddBond", previous) ||
			previous.phi != current.phi || previous.activationEnergy != current.activationEnergy) continue;
		bool sameOrder = previous.molecule1 == current.molecule1 &&
			previous.component1 == current.component1 && previous.molecule2 == current.molecule2 &&
			previous.component2 == current.component2;
		bool reverseOrder = previous.molecule1 == current.molecule2 &&
			previous.component1 == current.component2 && previous.molecule2 == current.molecule1 &&
			previous.component2 == current.component1;
		if (sameOrder || reverseOrder) return true;
	}
	return false;
}
} // namespace

bool NFinput::initReactionRules(
		TiXmlElement * pListOfReactionRules,
		System * s,
		map <string,double> &parameter,
		map<string,int> &allowedStates,
		bool blockSameComplexBinding,
		bool verbose,
		int &suggestedTraversalLimit)
{


	try {

		//First, loop through all the rules
		TiXmlElement *pRxnRule;
		// Use for quick lookup of reaction id for each name
		map <string, int> reaction_name_id_map;
		int reaction_count = 0;
		for ( pRxnRule = pListOfReactionRules->FirstChildElement("ReactionRule"); pRxnRule != 0; pRxnRule = pRxnRule->NextSiblingElement("ReactionRule"))
		{

			//First, scan the reaction rule for possible symmetries!!!
			map <string, component> symComps;
			map <string, component> symRxnCenter;

			if(!FindReactionRuleSymmetry(pRxnRule, s,
									parameter,
									allowedStates,
									symComps,
									symRxnCenter,
									verbose)) return false;

			// Begin with some basic parsing of the rules and reactant patterns

			//For each possible permuation of the reaction rule, let us create a separate reaction
			//to keep track of the result...
			vector < map <string,component> > permutations;
			generateRxnPermutations(permutations, symComps, symRxnCenter,verbose);

			unsigned int n_permutations = permutations.size();

			int firstOfRule = s->getNumOfReactions();
			for( unsigned int p=0; p<n_permutations; p++)
			{
				if (!initReactionRulePermutation(
						pRxnRule, s, parameter, allowedStates, blockSameComplexBinding,
						verbose, suggestedTraversalLimit, reaction_name_id_map,
						reaction_count, permutations, p))
				{
					return false;
				}
			}

			// Each permutation holds its share of the matches of a reactant whose
			// symmetric components it permutes.  A reactant counted once per
			// complex (MatchOnce) has to be counted over the permutations that
			// differ from one another in that reactant's components alone; tell
			// each reaction which those are.  Only where each permutation made
			// one reaction, so that permutation p is reaction firstOfRule + p.
			int endOfRule = s->getNumOfReactions();
			if (n_permutations > 1 && endOfRule - firstOfRule == (int)n_permutations)
			{
				vector <string> prefixes;
				TiXmlElement *pReactants = pRxnRule->FirstChildElement("ListOfReactantPatterns");
				for (TiXmlElement *pReactant = pReactants ? pReactants->FirstChildElement("ReactantPattern") : 0;
						pReactant != 0; pReactant = pReactant->NextSiblingElement("ReactantPattern"))
					prefixes.push_back(string(pReactant->Attribute("id") ? pReactant->Attribute("id") : "") + "_");

				// signature[p][r]: the components permutation p gives reactant r
				vector < vector <string> > signature(n_permutations, vector <string>(prefixes.size()));
				for (unsigned int p = 0; p < n_permutations; p++)
					for (map <string, component>::iterator it = permutations[p].begin(); it != permutations[p].end(); ++it)
						for (unsigned int r = 0; r < prefixes.size(); r++)
							if (it->first.compare(0, prefixes[r].size(), prefixes[r]) == 0)
								signature[p][r] += it->first + "=" + it->second.symPermutationName + ";";

				for (unsigned int p = 0; p < n_permutations; p++)
				{
					vector < vector <ReactionClass *> > siblings(prefixes.size());
					for (unsigned int r = 0; r < prefixes.size(); r++)
						for (unsigned int q = 0; q < n_permutations; q++)
						{
							if (q == p || signature[q][r] == signature[p][r]) continue;
							bool othersAlike = true;
							for (unsigned int r2 = 0; r2 < prefixes.size(); r2++)
								if (r2 != r && signature[q][r2] != signature[p][r2]) othersAlike = false;
							if (othersAlike) siblings[r].push_back(s->getReaction(firstOfRule + q));
						}
					s->getReaction(firstOfRule + p)->setPermutationSiblings(siblings);
				}
			}

		} //end loop through all reaction rules

		//If we got here, then by golly, I think we have a new reaction rule
		return true;

	} catch (const std::exception &e) {
		// bngsim: say why, as the log is all the host reports.
		cout<<"caught something when creating reaction rules: "<<e.what()<<endl;
		return false;
	} catch (...) {
		cout<<"caught something when creating reaction rules.."<<endl;
		return false;
	}

	return false;
}


bool NFinput::readObservableForTemplateMolecules(TiXmlElement *pObs,
		string observableName,
		vector <TemplateMolecule *> &tmList,
		vector <string> &stochRelation,
		vector <int> &stochQuantity,
		vector <bool> &matchOnce,
		System *s,
		map <string,double> &parameter,
		map<string,int> &allowedStates,
		int obsType,
		bool verbose,
		int &suggestedTraversalLimit,
		vector <int> *termGroupIds) {


	TiXmlElement *pListOfPatterns = pObs->FirstChildElement("ListOfPatterns");
	if(!pListOfPatterns) {
		cout<<"\n\n!! Warning:: Observable "<<observableName<<" contains no patterns!"<<endl;
		return true;
	}


	map <string, TemplateMolecule *> templates;

	//Read the pattern for symmetry
	TiXmlElement *pPattern;
	int patternIndex = -1;
	for ( pPattern = pListOfPatterns->FirstChildElement("Pattern"); pPattern != 0; pPattern = pPattern->NextSiblingElement("Pattern"))
	{
		patternIndex++;
		const char *patternName = pPattern->Attribute("id");
		if(!patternName) {
			cerr<<"Pattern tag in observable "<<observableName<<" without a valid 'id' attribute.  Quiting"<<endl;
			return false;
		}

		string relation = "";
		int quantity = -1;

		if(pPattern->Attribute("relation")) {
			if(pPattern->Attribute("quantity")) {
				relation = pPattern->Attribute("relation");
				try {
				quantity = NFutil::convertToInt(pPattern->Attribute("quantity"));
				} catch (std::runtime_error e) {
					cerr<<"I couldn't parse the 'quantity' value when creating pattern: "<<patternName<<endl;
					cerr<<e.what()<<endl;
					return false;
				}
			} else {
				cerr<<"Error when creating observable: "<<observableName<<": relation attribute for stoichiometric\n";
				cerr<<"observable was found without a matching quantity attribute."<<endl;
				return false;
			}
		}

		// A {MatchOnce} pattern counts a complex once, however many ways it
		// matches there (issue #163).
		bool patternMatchOnce = patternIsMatchOnce(pPattern);

		TiXmlElement *pListOfMols = pPattern->FirstChildElement("ListOfMolecules");
		if(pListOfMols) {

			//We only need to create a new template molecule for each case of symmetry
			//if the observable is a Molecules type and counts every match, or a
			//Species pattern with a count condition (==, <, ...): that condition is
			//on the number of matches in the complex, so every way of matching
			//equivalent sites has to be counted (#198).  The templates of one
			//pattern share a term group, whose matches are summed before the
			//condition is tested.
			if((obsType==Observable::MOLECULES && !patternMatchOnce) ||
					(obsType==Observable::SPECIES && !relation.empty()))
			{
				map <string, component> comps;
				map <string, component> symComps;
				map <string, component> symMap;

				//First, read the pattern for symmetry - if symmetries exist
				if(!readPatternForSymmetry(pListOfMols, s, patternName, comps, symComps, verbose)) return false;

				//Get the permutations that were created from the symmetries
				vector <map<string,component> > permutations;
				if(!generateRxnPermutations(permutations,symComps,symComps,verbose)) return false;

				//For each valid permutation, create a template molecule that can match it
				unsigned int n_permutations = permutations.size();
				for( unsigned int p=0; p<n_permutations; p++)
				{
					map <string,component> symMap = permutations.at(p);
					map <string,TemplateMolecule *> allTemplatesMap;
					TemplateMolecule *tm = readPattern(pListOfMols, s, parameter, allowedStates, patternName, allTemplatesMap, comps, symMap, verbose, suggestedTraversalLimit);
					if(tm==NULL) return false;
					tmList.push_back(tm);

					stochRelation.push_back(relation);
					stochQuantity.push_back(quantity);
					matchOnce.push_back(false);
					if(termGroupIds) termGroupIds->push_back(patternIndex);
					if(verbose && !relation.empty()) {
						cout<<"\t\t\t\t\tHas stoichiometric constraint: '"<<relation<<" "<<quantity<<"'"<<endl;
					}
				}
			}

			//Otherwise, we only have to match once, so we do this for species
			//and for a {MatchOnce} Molecules pattern
			else if(obsType==Observable::SPECIES || obsType==Observable::MOLECULES) {

				map <string,TemplateMolecule *> allTemplatesMap;
				map <string, component> comps;
				map <string, component> symMap;

				TemplateMolecule *tm = readPattern(pListOfMols, s, parameter, allowedStates, patternName, allTemplatesMap, comps, symMap, verbose, suggestedTraversalLimit);
				if(tm==NULL) return false;
				tmList.push_back(tm);
				stochRelation.push_back(relation);
				stochQuantity.push_back(quantity);
				matchOnce.push_back(patternMatchOnce);
				if(termGroupIds) termGroupIds->push_back(patternIndex);
				if(verbose && !relation.empty()) {
					cout<<"\t\t\t\t\tHas stoichiometric constraint: '"<<relation<<" "<<quantity<<"'"<<endl;
				}
			}

			//if the observable was not a valid type, we don't read anything
			else {}

		}
		else {
			cerr<<"Observable pattern in observable "<<observableName<<" without a valid 'ListOfMolecules'!  Quiting."<<endl;
			return false;
		}
	}


	return true;
}


bool NFinput::initObservables(
		TiXmlElement * pListOfObservables,
		System * s,
		map <string,double> &parameter,
		map<string,int> &allowedStates,
		bool verbose,
		int &suggestedTraversalLimit)
{
	try {
		//We will parse this in a similar manner to parsing species, except to say that we don't create
		//actual molecules, just template molecules.

		//First, we loop over all instances of the <Observable> tag
		TiXmlElement *pObs;
		for ( pObs = pListOfObservables->FirstChildElement("Observable"); pObs != 0; pObs = pObs->NextSiblingElement("Observable"))
		{

			string observableId="", observableName="", observableType="";

			//First get the observable name, id, and type
			if(!pObs->Attribute("id") || !pObs->Attribute("name") || !pObs->Attribute("type")) {
				cerr<<"Observable tag without a valid 'id' attribute.  Quiting"<<endl;
				return false;
			} else {
				observableId = pObs->Attribute("id");
				observableName = pObs->Attribute("name");
				observableType = pObs->Attribute("type");
			}
			if(verbose) cout<<"\t\tCreating Observable: '"<<observableName<<"' of type: '"<<observableType<<"'"<<endl;

			//Depending on the type of observable, we have to create it in a particular way
			NFutil::trim(observableType);
			if(observableType.compare("Molecules")==0)
			{
				//First, handle Molecules observables, which are counted for every instance
				//of the given pattern throughout the entire system (so when using identical component
				//names, a single molecule can match the pattern in potentially many ways.  This is
				//handled by cloning each of the ways that a molecule can match as a different template
				//molecule

				//First, read in the pattern as a list of template molecules, which creates the needed
				//symmetric templateMolecules as mentioned above
				vector <TemplateMolecule *> tmList;
				vector <string> stochRelation;
				vector <int> stochQuantity;
				vector <bool> matchOnce;
				if(!readObservableForTemplateMolecules(pObs,observableName,tmList,stochRelation,stochQuantity,matchOnce,s,parameter,allowedStates,Observable::MOLECULES,verbose,suggestedTraversalLimit)) {return false;}

				//Check if there are stoichiometric constraints
				bool hasStoichiometricConstraints = false;
				for (unsigned int i=0; i<stochRelation.size(); i++) {
					if (!stochRelation.at(i).empty()) {
						hasStoichiometricConstraints = true;
						break;
					}
				}

				//Create the observable, which in this case, is a MoleculesObservable
				MoleculesObservable *mo = nullptr;
				if (hasStoichiometricConstraints) {
					// auto-enable complex bookkeeping for stoichiometric Molecules observable
					if(!s->isUsingComplex()) {
						cout<<"Auto-enabling complex bookkeeping for Stoichiometric Molecules observable support."<<endl;
						s->setUsingComplex(true);
					}
					mo = new MoleculesObservable(observableName, tmList, stochRelation, stochQuantity);
				} else {
					mo = new MoleculesObservable(observableName, tmList);
				}
				mo->setMatchOnce(matchOnce);

				//Add the observable to each molecule type that will have to check in with this observable
				//Generally, there is just one - but if there are multiple patterns, then we have to match
				//each one separately...
				//
				//A {MatchOnce} pattern counts a complex, not a molecule, so such an observable is
				//counted per complex instead, as a Species observable is (issue #163). The System
				//has complex bookkeeping on for it: see modelNeedsComplexBookkeepingForPatterns().
				if (!mo->countsPerComplex()) {
					unordered_set <MoleculeType *> addedMolTypes;
					for(unsigned int k=0; k<tmList.size(); k++) {
						if (addedMolTypes.insert(tmList.at(k)->getMoleculeType()).second) {
							tmList.at(k)->getMoleculeType()->addMolObs(mo);
						}
					}
				}

				//Finally, add the observable to the system so that we can keep track of it for output
				s->addObservableForOutput(mo);

			}
			else if(observableType.compare("Species")==0) {

				cout<<"\nWarning!! Creating a Species Observable!  NFsim does not keep track of Species"<<endl;
				cout<<"by default, so this type of observable requires complex bookkeeping to be turned on"<<endl;
				cout<<"which makes NFsim run slower.  Be sure that you need this observable!\n"<<endl;

				if(!s->isUsingComplex()) {
					cout<<"Auto-enabling complex bookkeeping for Species observable support."<<endl;
					s->setUsingComplex(true);
				}

				//First, read in the pattern as a list of template molecules, which creates the needed
				//symmetric templateMolecules as mentioned above
				vector <TemplateMolecule *> tmList;
				vector <string> stochRelation;
				vector <int> stochQuantity;
				vector <bool> matchOnce;
				vector <int> termGroupIds;
				if(!readObservableForTemplateMolecules(pObs,observableName,tmList,stochRelation,stochQuantity,matchOnce,s,parameter,allowedStates,Observable::SPECIES,verbose, suggestedTraversalLimit, &termGroupIds)) {return false;}

				SpeciesObservable *so = new SpeciesObservable(observableName,tmList,stochRelation,stochQuantity);
				so->setTermGroupIds(termGroupIds);
				s->addObservableForOutput(so);

			}
			else
			{
				cerr<<"Cannot create an Observable of type '"<<observableType<<"'."<<endl;
				cerr<<"The only valid types in NFsim are: 'Molecules' and 'Species', case sensitive."<<endl;
				return false;
			}

		}

		//Getting here means success!
		return true;

	} catch (...) {
		//oh no, what happened this time?
		return false;
	}

	return false;
}









TemplateMolecule *NFinput::readPattern(
		TiXmlElement * pListOfMol,
		System * s,
		map <string,double> &parameter,
		map <string,int> &allowedStates,
		string patternName,
		map <string , TemplateMolecule *> &templates,
		map <string, component> &comps,
		map <string, component> &symMap,
		bool verbose,
		int &suggestedTraversalLimit,
		Compartment *defaultCompartment)
{
	if (!resolvePatternCompartment(pListOfMol->Parent(), s, defaultCompartment)) return NULL;
	try {

		//A vector to hold each template molecule as we compose the entire template molecule
		vector < TemplateMolecule * > tMolecules;

		//Maps that map binding site ids into a molecule location in the molecules vector
		//and the name of the binding site
		map <string, string> bSiteSiteMapping;
		map <string, int> bSiteMolMapping;

		//vectors that keep track of the states and thier specified values as we create the templates
		vector <string> stateName;
		vector <double> stateValue;

		vector <string> emptyBondSite;
		vector <string> occupiedBondSite;

		//An iterator
		vector <string>::iterator strVecIter;


		// Now loop through the molecules in the list
		TiXmlElement *pMol;
		for ( pMol = pListOfMol->FirstChildElement("Molecule"); pMol != 0; pMol = pMol->NextSiblingElement("Molecule"))
		{
			//First get the type of molecule and retrieve the moleculeType object from the system
			string molName, molUid;
			if(!pMol->Attribute("name") || ! pMol->Attribute("id")) {
				cerr<<"!!!Error.  Invalid 'Molecule' tag found when creating pattern '"<<patternName<<"'. Quitting"<<endl;
				return NULL;
			} else {
				molName = pMol->Attribute("name");
				molUid = pMol->Attribute("id");
			}


			//Generate an error for any null or trash molecule
			if(molName=="Null" || molName=="NULL" || molName=="null") {
				cerr<<"\n\nError!  You cannot include a 'null' molecule in any reactant or observable pattern!"<<endl;
				cerr<<"Null is a keyword in NFsim used for degradation, so cannot be used.  Check your"<<endl;
				cerr<<"rules and patterns and remove any usage of 'Null' or 'null' or 'NULL'."<<endl;
				exit(1);
			}
			if(molName=="Trash" || molName=="TRASH" || molName=="trash") {
				cerr<<"\n\nError!  You cannot include a 'trash' molecule in any reactant or observable pattern!"<<endl;
			    cerr<<"Trash is a keyword in NFsim used for degradation, so cannot be used.  Check your"<<endl;
			    cerr<<"rules and patterns and remove any usage of 'Trash' or 'trash' or 'TRASH'."<<endl;
				exit(1);
			}


			//Get the moleculeType and create the actual template
			MoleculeType *moltype = s->getMoleculeTypeByName(molName);
			TemplateMolecule *tempmol = new TemplateMolecule(moltype);

			// Check for compartment constraint
			if (pMol->Attribute("compartment")) {
				string compartmentId = pMol->Attribute("compartment");
				Compartment * c = s->getCompartment(compartmentId);
				if (c) {
					tempmol->setCompartment(c);
				} else {
					cerr << "!!!Error. Pattern '" << patternName << "' refers to unknown compartment '" << compartmentId << "' in molecule '" << molUid << "'. Quitting" << endl;
					return NULL;
				}
			}
			if (defaultCompartment != NULL) {
				// Species-level Pattern/@compartment (e.g. `@PM:L().R()` or `@PM:L()`):
				// constrains the complex's species compartment rather than each
				// individual molecule's compartment (RuleWorld/nfsim#184).
				tempmol->setSpeciesCompartment(defaultCompartment);
				s->setHasSpeciesCompartmentPatterns(true);
			}
			if(verbose) cout<<"\t\t\t\tIncluding Molecule of type: "<<molName<<" with local id: " << molUid<<endl;

			//Create a comp element that matches onto this molecule so we can retrieve
			//any pointers to this molecule (for instance, to allow deletion of this molecule)
			component c(tempmol,"");
			comps.insert(pair <string, component> (molUid,c));


			//Loop through the components of the molecule in order to set state values
			TiXmlElement *pListOfComp = pMol->FirstChildElement("ListOfComponents");
			if(pListOfComp)
			{
				TiXmlElement *pComp;
				for ( pComp = pListOfComp->FirstChildElement("Component"); pComp != 0; pComp = pComp->NextSiblingElement("Component"))
				{
					//Get the basic components of this molecule
					string compId, compName, compBondCount;
					if(!pComp->Attribute("id") || !pComp->Attribute("name") || !pComp->Attribute("numberOfBonds")) {
						cerr<<"!!!Error.  Invalid 'Component' tag found when creating '"<<molUid<<"' of pattern '"<<patternName<<"'. Quitting"<<endl;
						return NULL;
					} else {
						compId = pComp->Attribute("id");
						compName = pComp->Attribute("name");
						compBondCount = pComp->Attribute("numberOfBonds");
					}

					//Set up basic component info so we can go back to it if need be...
					component c(tempmol,compName);
					comps.insert(pair <string, component> (compId,c));


					//////////////////////////////////////////////////////
					//////////////////////////////////////////////////////

					// For debugging: does this component actually exist?



					//////////////////////////////////////////////////////
					//////////////////////////////////////////////////////
					//////////////////////////////////////////////////////
					// Handle equivalent components off reaction center differently
					// it is off reaction center if 1) it is an eq component and 2) it is not in the symMap
					if(symMap.find(compId)==symMap.end() && moltype->isEquivalentComponent(compName)) {
						int stateConstraint = -1;
						if(pComp->Attribute("state")) {
							string compStateValue = pComp->Attribute("state");
							if(compStateValue!="*" && compStateValue!="?") {
								if(allowedStates.find(molName+"_"+compName+"_"+compStateValue)==allowedStates.end()) {
									cerr<<"You are trying to give a pattern of type '"<<molName<<"', but you gave an "<<endl;
									cerr<<"invalid state! The state you gave was: '"<<compStateValue<<"'.  Quitting now."<<endl;
									return nullptr;
								} else {
									//State is a valid allowed state, so push it onto our list
									stateConstraint = allowedStates.find(molName+"_"+compName+"_"+compStateValue)->second;
								}
							}
						}

						//Check it as a binding site...
						int bondConstraint = TemplateMolecule::NO_CONSTRAINT;
						if(pComp->Attribute("numberOfBonds")) {
							string numOfBonds = pComp->Attribute("numberOfBonds");
							int numOfBondsInt = -1;

							//const int MUST_BE_OCCUPIED = -2;
							//const int EITHER_WAY_WORKS = -3;
							if(numOfBonds.compare("+")==0) {
								bondConstraint = TemplateMolecule::OCCUPIED;
							} else if(numOfBonds.compare("*")==0) {
								bondConstraint = TemplateMolecule::NO_CONSTRAINT;
							} else if(numOfBonds.compare("?")==0) {
								bondConstraint = TemplateMolecule::NO_CONSTRAINT;
							} else {
								try {
									numOfBondsInt = NFutil::convertToInt(numOfBonds);
								} catch (std::runtime_error e) {
									cerr<<"I couldn't parse the numberOfBonds value when creating pattern: "<<patternName<<endl;
									cerr<<e.what()<<endl;
									return nullptr;
								}

								if(numOfBondsInt==0) {
									bondConstraint = TemplateMolecule::EMPTY;
								} else if (numOfBondsInt==1) {
									bondConstraint = TemplateMolecule::OCCUPIED;
									bSiteSiteMapping[compId] = compName;
									bSiteMolMapping[compId] = tMolecules.size();
								} else {
									cerr<<"I can only handle a site that has 0 or 1 bonds in pattern: "<<patternName<<endl;
									cerr<<"You gave me "<<numOfBondsInt<<" instead for component "<<compName<<endl;
									return nullptr;
								}
							}
						}
						tempmol->addSymCompConstraint(compName,compId,bondConstraint,stateConstraint);


					//////////////////////////////////////////////////////
					//////////////////////////////////////////////////////
					//////////////////////////////////////////////////////
					} else {
						//Read in a state, if it is in fact has an associated state
						if(pComp->Attribute("state")) {
							string compStateValue = pComp->Attribute("state");

							//Make sure the given state is allowed (we allow for wildcards...)
							if(compStateValue!="*" && compStateValue!="?") {
								if(allowedStates.find(molName+"_"+compName+"_"+compStateValue)==allowedStates.end()) {
									cerr<<"You are trying to give a pattern of type '"<<molName<<"', but you gave an "<<endl;
									cerr<<"invalid state! The state you gave was: '"<<compStateValue<<"'.  Quitting now."<<endl;
									return nullptr;
								} else {
									//State is a valid allowed state, so push it onto our list
									int stateValueInt = allowedStates.find(molName+"_"+compName+"_"+compStateValue)->second;

									//Make sure we catch symmetric components in the case of a state change...
									component *symC;  //cout<<"state value: "<< compId;
									if(!lookup(symC, compId, comps, symMap)) {
										cerr<<"Could not find the symmetric component when creating a component state, but there\n";
										cerr<<"should have been one!!  I don't know what to do, so I'll quit."<<endl;
										return nullptr;
									}
									stateName.push_back(symC->symPermutationName);
									stateValue.push_back(stateValueInt);
								}
							}
						}

						//Check it as a binding site...
						if(pComp->Attribute("numberOfBonds")) {
							string numOfBonds = pComp->Attribute("numberOfBonds");
							int numOfBondsInt = -1;

							//Only try to parse this bond as a number if the number
							//of bonds is not the '+' character.  The '+' character implies
							//that the site is occupied without explicitly specifying who it is
							//bound to.  Now also handles the wild card character (implying that
							//it can be bound or unbound - it doesn't matter.
							const int MUST_BE_OCCUPIED = -2;
							const int EITHER_WAY_WORKS = -3;
							if(numOfBonds.compare("+")==0) {
								numOfBondsInt = MUST_BE_OCCUPIED;
							} else if(numOfBonds.compare("*")==0) {
								numOfBondsInt = EITHER_WAY_WORKS;
							} else if(numOfBonds.compare("?")==0) {
								numOfBondsInt = EITHER_WAY_WORKS;
							} else {
								try {
									numOfBondsInt = NFutil::convertToInt(numOfBonds);
								} catch (std::runtime_error e) {
									cerr<<"I couldn't parse the numberOfBonds value when creating pattern: "<<patternName<<endl;
									cerr<<e.what()<<endl;
									return nullptr;
								}
							}


							//Look up this site in case we have some symmetry going on...
							component *symC;
							if(!lookup(symC, compId, comps, symMap)) {
								cerr<<"Could not find the symmetric component when creating a binding site, but there\n";
								cerr<<"should have been one!!  I don't know what to do, so I'll quit."<<endl;
								return nullptr;
							}

							if(numOfBondsInt==MUST_BE_OCCUPIED) {
								occupiedBondSite.push_back(symC->symPermutationName);
							} else if(numOfBondsInt==EITHER_WAY_WORKS) {
								//add nothing if either way works of course!  There
								//is no constraint (the two ways are either bonded or not bonded)
							} else if(numOfBondsInt==0) {
								emptyBondSite.push_back(symC->symPermutationName);
							} else if (numOfBondsInt==1) {
								bSiteSiteMapping[compId] = symC->symPermutationName;
								bSiteMolMapping[compId] = tMolecules.size();
							} else {
								cerr<<"I can only handle a site that has 0 or 1 bonds in pattern: "<<patternName<<endl;
								cerr<<"You gave me "<<numOfBondsInt<<" instead for component "<<compName<<endl;
								return nullptr;
							}
						}

					} // end if statement over symmetric components
					//////////////////////////////////////////////////////
					//////////////////////////////////////////////////////
					//////////////////////////////////////////////////////

				} //end loop over components
			} //end if statement for compenents to exist


			//Loop through the states and set the constraints we need to set
			int k=0;
			for(strVecIter = stateName.begin(); strVecIter != stateName.end(); k++, strVecIter++ )
			{
				tempmol->addComponentConstraint(*strVecIter,(int)stateValue.at(k));
			}
			for(strVecIter = emptyBondSite.begin(); strVecIter != emptyBondSite.end(); strVecIter++ )
			{
				tempmol->addEmptyComponent(*strVecIter);
			}
			for(strVecIter = occupiedBondSite.begin(); strVecIter != occupiedBondSite.end(); strVecIter++ )
			{
				tempmol->addBoundComponent(*strVecIter);
			}





			//Update our data storage with the new template and empty out the things we don't need
			templates.insert(pair <string, TemplateMolecule *> (molUid,tempmol));
			tMolecules.push_back(tempmol);
			stateName.clear();
			stateValue.clear();
			emptyBondSite.clear();
			occupiedBondSite.clear();
		}

		//Here is where we add the bonds to the template molecules in the pattern
		TiXmlElement *pListOfBonds = pListOfMol->NextSiblingElement("ListOfBonds");
		if(pListOfBonds)
		{
			//First get the information on the bonds in the complex
			TiXmlElement *pBond;
			for ( pBond = pListOfBonds->FirstChildElement("Bond"); pBond != 0; pBond = pBond->NextSiblingElement("Bond"))
			{
				//First, grab the bond information that we need to set things up
				string bondId, bSite1, bSite2;
				if(!pBond->Attribute("id") || !pBond->Attribute("site1") || !pBond->Attribute("site2")) {
					cerr<<"!! Invalid Bond tag for pattern: "<<patternName<<".  Quitting."<<endl;
					return nullptr;
				} else {
					bondId = pBond->Attribute("id");
					bSite1 = pBond->Attribute("site1");
					bSite2 = pBond->Attribute("site2");
				}


				//Get the information on this bond that tells us which molecules to connect
				try {




					//First look up the info from the component maps
					auto it_site1 = bSiteSiteMapping.find(bSite1);
					auto it_site1_mol = bSiteMolMapping.find(bSite1);
					auto it_site2 = bSiteSiteMapping.find(bSite2);
					auto it_site2_mol = bSiteMolMapping.find(bSite2);
					if(		it_site1!=bSiteSiteMapping.end() &&
							it_site1_mol!=bSiteMolMapping.end() &&
							it_site2!=bSiteSiteMapping.end() &&
							it_site2_mol!=bSiteMolMapping.end()
							) {

						string bSiteName1 = it_site1->second;
						int bSiteMolIndex1 = it_site1_mol->second;
						string bSiteName2 = it_site2->second;
						int bSiteMolIndex2 = it_site2_mol->second;
						TemplateMolecule::bind(tMolecules.at(bSiteMolIndex1),bSiteName1.c_str(),bSite1,
								tMolecules.at(bSiteMolIndex2),bSiteName2.c_str(),bSite2);

						//Erase the bonds to make sure we don't add them again
						bSiteSiteMapping.erase(it_site1);
						bSiteMolMapping.erase(it_site1_mol);
						bSiteSiteMapping.erase(it_site2);
						bSiteMolMapping.erase(it_site2_mol);
					} else {

						cerr<<"here"<<endl;
						cerr<<"!!!!Invalid site value for bond: '"<<bondId<<"' when creating pattern '"<<patternName<<"'. "<<endl;
						cerr<<"This may be caused because you are adding two bonds to one binding site or because you listed"<<endl;
						cerr<<"a binding site at the end of the pattern that does not exist.  Quitting"<<endl;
						return nullptr;
					}
				} catch (exception& e) {

					cerr<<e.what()<<endl;

					cerr<<"now here"<<endl;

					cerr<<"!!!!Invalid site value for bond: '"<<bondId<<"' when creating pattern '"<<patternName<<"'. "<<endl;
					cerr<<"This may be caused because you are adding two bonds to one binding site or because you listed"<<endl;
					cerr<<"a binding site at the end of the pattern that does not exist.  Quitting"<<endl;
					return nullptr;
				}
			}
		}

		//Now, we have to loop through all the bonds that we did not explicitly use, but that we set to bonded
		//this must be a constraint on our pattern.
		try {
			map<string,string>::iterator strMapit;
			for(strMapit = bSiteSiteMapping.begin(); strMapit != bSiteSiteMapping.end(); strMapit++ ) {
				string bSiteId = (*strMapit).first;
				string bSiteName = (*strMapit).second;
				int bSiteMolIndex = bSiteMolMapping.find(bSiteId)->second;

				//skip symmetric sites here, because we already considered them earlier...
				if(tMolecules.at(bSiteMolIndex)->getMoleculeType()->isEquivalentComponent(bSiteName.c_str())) {
					continue;
				}

				tMolecules.at(bSiteMolIndex)->addBoundComponent(bSiteName);
			}
		} catch (exception& e) {
			cerr<<"Something went wacky when I was parsing pattern '"<<patternName<<"'."<<endl;
			cerr<<"It happened as I was trying to add an occupied binding site to a template molecule."<<endl;
			return nullptr;
		}




		//Now we have to find disjointed sets - that is whenever we have a Template
		//Molecule that is connected, but not explicitly through bonds, we have to
		//connect them via the connectedTo specification


		vector <vector <TemplateMolecule *> > sets;
		vector <int> uniqueSetId;
		int setCount = TemplateMolecule::getNumDisjointSets(tMolecules,sets,uniqueSetId);



		if(setCount>1) {
			// Auto-enable complex bookkeeping for disjoint patterns
			if(!s->isUsingComplex()) {
				cout<<"Auto-enabling complex bookkeeping for disjoint pattern support."<<endl;
				s->setUsingComplex(true);
			}

			cout<<"\nFound disjoint sets in a pattern. (As in A().B(), with no explicit connection through components)\n";
			cout<<"Warning!  These type of patterns can be dangerous!!  They also make NFsim run slower!\n";
			cout<<"If you can express this pattern without this syntax, it is highly advised!\n"<<endl;

			//Add the connected-to connections
			int tm1=0; int tm2=0;

			//connect them in order, 0 to 1, then 1 to 2, then 2 to 3...
			for(int cSet=0; cSet<(setCount-1); cSet++) {

				for(unsigned int i=0; i<tMolecules.size(); i++) {
					if(uniqueSetId.at(i)==cSet) { tm1=i; break; }
				}
				for(unsigned int i=0; i<tMolecules.size(); i++) {
					if(uniqueSetId.at(i)==(cSet+1)) { tm2=i; break; }
				}
				int ctIndex1=tMolecules.at(tm1)->getN_connectedTo();
				int ctIndex2=tMolecules.at(tm2)->getN_connectedTo();
				tMolecules.at(tm1)->addConnectedTo(tMolecules.at(tm2),ctIndex2);
				tMolecules.at(tm2)->addConnectedTo(tMolecules.at(tm1),ctIndex1);
			}





		}


		//The number of templateMolecules in this pattern will give us the depth of the traversal that we could
		//ever really encounter in the system, so we should suggest that this be the traversal limit if it
		//is higher than what has already been suggested.
		// +1 accounts for cases where a reaction creates/destroys a bond, requiring one extra hop.
		if((int)tMolecules.size() + 1 > suggestedTraversalLimit) {
			suggestedTraversalLimit = (int)tMolecules.size() + 1;
		}

		//Grab the first template molecule from the list, and arbitrarily set this as the root
		if(tMolecules.empty()){
			cerr<<"You have a pattern named "<<patternName<<" that doesn't include any actual patterns!  (Or I just couldn't find any)"<<endl;
			cerr<<"Therefore, I see no other choice than to quit until you fix the problem."<<endl;
			return nullptr;
		}
		TemplateMolecule *finalTemplate = tMolecules.at(0);

		tMolecules.clear();
		bSiteMolMapping.clear();
		bSiteSiteMapping.clear();


		//Add a pointer to this reactant as a component so that we can get to it on deletes
		component c(finalTemplate, "");
		comps.insert(pair <string, component> (patternName,c));


		if(verbose) { cout<<"\t\t\t\t => Final processed pattern: "<<finalTemplate->getPatternString()<<endl; }
		return finalTemplate;
	} catch (...) {
		//Here's our final catch all!
		return nullptr;
	}

	return nullptr;
}


bool NFinput::readProductPattern(
		TiXmlElement * pListOfMol,
		System * s, map <string,double> &parameter,
		map<string,int> &allowedStates,
		string patternName,
		vector <MoleculeType *> &productMoleculeTypes,
		vector < vector <int> > &stateInformation,
		vector < vector <int> > &bindingSiteInformation,
		bool verbose,
		Compartment *defaultCompartment)
{
	if (!resolvePatternCompartment(pListOfMol->Parent(), s, defaultCompartment)) return false;
	try {

		//Variables to remember the index of things
		const int proMolTypeIndex = 0;
		const int stateIndex = 1, stateValue=2;
		const int bSiteIndex = 1, partnerMolTypeIndex = 2, partnerBsiteIndex = 3;

		//First, set up the stateInformation vector
		{
			//v1 maps index into productMoleculetypes, v2 maps the stateIndex
			//v3 maps the state value
			vector <int> v1,v2,v3;
			stateInformation.push_back(v1);
			stateInformation.push_back(v2);
			stateInformation.push_back(v3);
		}

		//And here we go with the bindingSiteInformation vector
		{
			//v1 maps index into productMoleculetypes, v2 maps the bindingSiteIndex
			//v3 maps the partner's index into productMoleculeTypes, and v4 maps the
			vector <int> v1,v2,v3, v4;
			bindingSiteInformation.push_back(v1);
			bindingSiteInformation.push_back(v2);
			bindingSiteInformation.push_back(v3);
			bindingSiteInformation.push_back(v4);
		}

		//Some mappings to keep track of binding sites
		map <string, string> bSiteSiteMapping;
		map <string, int> bSiteMolMapping;

		//Map the ids of the molecules with thier location in the productMoleculeTypes vector
		map <string,int> uniqueIdMapping;

		// Now loop through the molecules in the list
		TiXmlElement *pMol;
		bool foundTrash = false;
		for ( pMol = pListOfMol->FirstChildElement("Molecule"); pMol != 0; pMol = pMol->NextSiblingElement("Molecule"))
		{
			//First get the type of molecule and retrieve the moleculeType object from the system
			string molName, molUid;
			if(!pMol->Attribute("name") || ! pMol->Attribute("id")) {
				cerr<<"!!!Error.  Invalid 'Molecule' tag found when creating product pattern '"<<patternName<<"'. Quitting"<<endl;
				return false;
			} else {
				molName = pMol->Attribute("name");
				molUid = pMol->Attribute("id");
			}

			//Skip anything that is a null molecule
			if(molName=="Null" || molName=="NULL" || molName=="null") {
				if(verbose) cout<<"\t\t\t\tskipping a null molecule in product pattern..."<<endl;
				foundTrash=true;
				continue;
			}
			//Skip anything that is trash molecule
			if(molName=="Trash" || molName=="TRASH" || molName=="trash") {
				if(verbose) cout<<"\t\t\t\tskipping a trash molecule in product pattern..."<<endl;
				foundTrash=true;
				continue;
			}

			// This legacy overload records only molecule types, so a per-molecule
			// compartment is unrepresentable here: fail closed rather than
			// silently ignoring it.
			if (pMol->Attribute("compartment") || defaultCompartment) {
				cerr << "!!!Error. Product pattern '" << patternName << "' molecule '" << molUid << "' carries a compartment that readProductPattern cannot represent. Quitting" << endl;
				return false;
			}

			//Retrieve the moleculeType and remember it
			MoleculeType *moltype = s->getMoleculeTypeByName(molName);
			productMoleculeTypes.push_back(moltype);

			int currentMoleculeTypeIndex = productMoleculeTypes.size()-1;
			uniqueIdMapping.insert(pair<string,int>(molUid,currentMoleculeTypeIndex));

			if(verbose) cout<<"\t\t\t\tIncluding Product Molecule of type: "<<molName<<" with local id: " << molUid<<endl;

			//Loop through the components of the molecule in order to remember state values
			TiXmlElement *pListOfComp = pMol->FirstChildElement("ListOfComponents");
			if(pListOfComp)
			{
				TiXmlElement *pComp;
				for ( pComp = pListOfComp->FirstChildElement("Component"); pComp != 0; pComp = pComp->NextSiblingElement("Component"))
				{
					//Get the basic components of this molecule
					string compId, compName, compBondCount;
					if(!pComp->Attribute("id") || !pComp->Attribute("name") || !pComp->Attribute("numberOfBonds")) {
						cerr<<"!!!Error.  Invalid 'Component' tag found when creating '"<<molUid<<"' of pattern '"<<patternName<<"'. Quitting"<<endl;
						return false;
					} else {
						compId = pComp->Attribute("id");
						compName = pComp->Attribute("name");
						compBondCount = pComp->Attribute("numberOfBonds");
					}


					//Read in a state, if it is in fact a state
					if(pComp->Attribute("state")) {
						string compStateValue = pComp->Attribute("state");

						//Make sure the given state is allowed
						if(isRelativeProductStateAnnotation(pComp, moltype)) {
							// The StateChange operation applies PLUS/MINUS.
						} else if(allowedStates.find(molName+"_"+compName+"_"+compStateValue)==allowedStates.end()) {
							cerr<<"You are trying to give a pattern of type '"<<molName<<"', but you gave an "<<endl;
							cerr<<"invalid state! The state you gave was: '"<<compStateValue<<"'.  Quitting now."<<endl;
							return false;
						} else {
							//State is a valid allowed state, so push it onto our lists to remember it
							int stateValueInt = allowedStates.find(molName+"_"+compName+"_"+compStateValue)->second;
							stateInformation.at(proMolTypeIndex).push_back(currentMoleculeTypeIndex);
							stateInformation.at(stateIndex).push_back(moltype->getCompIndexFromName(compName));
							stateInformation.at(stateValue).push_back(stateValueInt);
						}
					}

					//Otherwise, parse it as a binding site - here we just check to make sure the number of
					//bonds specified is 0 or 1, and remember the site if it was set to 1.  This way we ensure
					//that you can't specify the site has zero bonds, but later try to add a bond there.
					if(pComp->Attribute("numberOfBonds")) {
						string numOfBonds = pComp->Attribute("numberOfBonds");
						int numOfBondsInt = -1;
						//string bondConstraint;

						//const int MUST_BE_OCCUPIED = -2;
						//const int EITHER_WAY_WORKS = -3;
						if(numOfBonds.compare("+")==0) {
							//bondConstraint = TemplateMolecule::OCCUPIED;
							//numOfBondsInt=1;
						} else if(numOfBonds.compare("*")==0) {
							//bondConstraint = TemplateMolecule::NO_CONSTRAINT;
						} else if(numOfBonds.compare("?")==0) {
							//bondConstraint = TemplateMolecule::NO_CONSTRAINT;
						} else {
							try {
								numOfBondsInt = NFutil::convertToInt(numOfBonds);
							} catch (std::runtime_error e) {
								cerr<<"I couldn't parse the numberOfBonds value when creating pattern: "<<patternName<<endl;
								cerr<<e.what()<<endl;
								return false;
							}
							if (numOfBondsInt==1) {
								bSiteSiteMapping[compId] = compName;
								bSiteMolMapping[compId] = currentMoleculeTypeIndex;
							} else if (numOfBondsInt!=0) {
								cerr<<"I can only handle a site that has 0 or 1 bonds in pattern: "<<patternName<<endl;
								cerr<<"You gave me "<<numOfBondsInt<<" instead for component "<<compName<<endl;
								return false;
							}
						}


					}
				} //end loop over components
			} //end if statement for compenents to exist
		} // end loop over molecules



		//Here is where we find the bonds that need to be created
		TiXmlElement *pListOfBonds = pListOfMol->NextSiblingElement("ListOfBonds");
		if(pListOfBonds)
		{
			//First get the information on the bonds in the complex
			TiXmlElement *pBond;
			for ( pBond = pListOfBonds->FirstChildElement("Bond"); pBond != 0; pBond = pBond->NextSiblingElement("Bond"))
			{
				//First, grab the bond information that we need to set things up
				string bondId, bSite1, bSite2;
				if(!pBond->Attribute("id") || !pBond->Attribute("site1") || !pBond->Attribute("site2")) {
					cerr<<"!! Invalid Bond tag for pattern: "<<patternName<<".  Quitting."<<endl;
					return false;
				} else {
					bondId = pBond->Attribute("id");
					bSite1 = pBond->Attribute("site1");
					bSite2 = pBond->Attribute("site2");
				}


				//Get the information on this bond that tells us which molecules to connect
				try {

					//First look up the info and add the bond
					auto it_site1 = bSiteSiteMapping.find(bSite1);
					auto it_site1_mol = bSiteMolMapping.find(bSite1);
					auto it_site2 = bSiteSiteMapping.find(bSite2);
					auto it_site2_mol = bSiteMolMapping.find(bSite2);
					string bSiteName1 = it_site1->second;
					int bSiteMolTypeIndex1 = it_site1_mol->second;
					string bSiteName2 = it_site2->second;
					int bSiteMolIndex2 = it_site2_mol->second;

					//Add the information to the list
					bindingSiteInformation.at(proMolTypeIndex).push_back(bSiteMolTypeIndex1);
					unsigned int bSiteIndex1 = productMoleculeTypes.at(bSiteMolTypeIndex1)->getCompIndexFromName(bSiteName1);
					bindingSiteInformation.at(bSiteIndex).push_back(bSiteIndex1);
					bindingSiteInformation.at(partnerMolTypeIndex).push_back(bSiteMolIndex2);
					unsigned int bSiteIndex2 = productMoleculeTypes.at(bSiteMolIndex2)->getCompIndexFromName(bSiteName2);
					bindingSiteInformation.at(partnerBsiteIndex).push_back(bSiteIndex2);

					//Erase the bonds to make sure we don't add them again
					bSiteSiteMapping.erase(it_site1);
					bSiteMolMapping.erase(it_site1_mol);
					bSiteSiteMapping.erase(it_site2);
					bSiteMolMapping.erase(it_site2_mol);
				} catch (exception& e) {
					cerr<<"here we are"<<endl;

					cerr<<"!!!!Invalid site value for bond: '"<<bondId<<"' when creating product pattern '"<<patternName<<"'. "<<endl;
					cerr<<"This may be caused because you are adding two bonds to one binding site or because you listed"<<endl;
					cerr<<"a binding site at the end of the pattern that does not exist.  Quitting"<<endl;
					return false;
				}
			}
		}


		//Make sure we actually did something!
		if(productMoleculeTypes.empty()){
			if(foundTrash) {
				if(verbose) cout<<"\t\t\t\tWarning: You have an add molecule rule, but only a Trash or Null pattern listed..."<<endl;
				return true;
			}
			cerr<<"You have a product pattern named "<<patternName<<" that doesn't include any actual patterns!  (Or I just couldn't find any)"<<endl;
			cerr<<"Therefore, I see no other choice than to quit until you fix the problem."<<endl;
			return false;
		}

		bSiteMolMapping.clear();
		bSiteSiteMapping.clear();
		return true;
	} catch (...) {
		//Here's our final catch all!
		return false;
	}

	return false;
}



bool NFinput::readProductMolecule(
		TiXmlElement * pMol,
		System * s,
		map <string,double> & parameter,
		map<string,int> & allowedStates,
		string patternName,
		vector <MoleculeCreator *> & moleculeCreatorsList,
		map <string, component> & comps,
		vector <Compartment *> & productCompartments,
		bool verbose,
		Compartment *defaultCompartment)
{
	if (!resolvePatternCompartment(pMol->Parent()->Parent(), s, defaultCompartment)) return false;
	try
	{
		// this will hold the template molecule
		TemplateMolecule * tempmol;
		// this holds a pointer to the molecule type
		MoleculeType     * moltype;
		// this will hold the state information
		vector < pair <int,int> >  component_states;


		//First get the type of molecule and retrieve the moleculeType object from the system
		string molName, molUid;

		if( !pMol->Attribute("name") || !pMol->Attribute("id") )
		{
			cerr << "!!!Error.  Invalid 'Molecule' tag found when creating product molecule '"
			     << patternName << "'. Quitting" << endl;
			return false;
		}

		molName = pMol->Attribute("name");
		molUid  = pMol->Attribute("id");


		//Skip anything that is a null molecule
		if(molName=="Null" || molName=="NULL" || molName=="null")
		{
			if(verbose) cout<<"\t\t\t\treadProductMolecule is ignoring " << molName << " molecule..."<<endl;
			return true;
		}

		//Skip anything that is trash molecule
		if(molName=="Trash" || molName=="TRASH" || molName=="trash")
		{
			if(verbose) cout<<"\t\t\t\treadProductMolecule is ignoring " << molName << " molecule..."<<endl;
			return true;
		}


		// Retrieve the moleculeType and remember it
		moltype = s->getMoleculeTypeByName( molName );

		// Create the TemplateMolecule
		tempmol = new TemplateMolecule( moltype );

		Compartment * comp = NULL;
		if (pMol->Attribute("compartment")) {
			string compartmentId = pMol->Attribute("compartment");
			comp = s->getCompartment(compartmentId);
			if (comp) {
				tempmol->setCompartment(comp);
				productCompartments.push_back(comp);
			} else {
				cerr << "!!!Error. Pattern '" << patternName << "' refers to unknown compartment '" << compartmentId << "' in product molecule '" << molUid << "'. Quitting" << endl;
				return false;
			}
		} else if (defaultCompartment != NULL) {
			// Species-level ProductPattern/@compartment (e.g. `@EC:A()`): an
			// explicit Molecule/@compartment keeps precedence (molecule wins,
			// as in the direct AST/compiled lowering); otherwise inherit the
			// default and record it for zero-order volume conversion.
			comp = defaultCompartment;
			tempmol->setCompartment(comp);
			productCompartments.push_back(comp);
		}

		// Create a component object for this molecule
		component c_mol(tempmol,"");
		comps.insert( pair <string, component> (molUid,c_mol) );


	    // Write some info if verbose
		if(verbose) cout << "\t\t\t\tIncluding Product Molecule of type: " << molName
		                 << " with local id: " << molUid << endl;


		// BEGIN building the symmetric component list that we need to consider
		// we have to remember the symmetric sites- the input file is going to provide us
		// with the generic site name, but to actually create the molecule, those site names
		// must be mapped onto a specific site name.  So here, we use the molecule type
		// to create us a vector of queues of names that, when given a generic site component, such
		// as 'r', will return us the next available specific site name, such as 'r3' (if we
		// have used up 'r1' and 'r2' already).  This also allows us to check at the end
		// if we used up all the sites, because if we didn't, then this new molecule has
		// not been completely specified.  --michael

		//step 1: generate the vector of queues.  The way this is set up is the vector is as
		//long as the number of equivalence classes (which is the number of unique site names)
		//and for each type of symmetric site, we list all the individual names of the specific
		//sites.
		int numberOfSymmetricSites = moltype->getNumOfEquivalencyClasses();
		vector < queue <string> > symmetricSitesNotUsed;
		for(int i=0; i<numberOfSymmetricSites; i++)
		{
			queue <string> q;
			symmetricSitesNotUsed.push_back(q);
		}




		//step 2: loop over the molecules components and populate the vector of queues
        for(int k=0; k<moltype->getNumOfComponents(); k++) {

        	string compName = moltype->getComponentName(k);

        	// if the component is symmetric...
        	if(moltype->isEquivalentComponent(k)) {

        		string genericCompName = moltype->getEquivalenceClassComponentNameFromComponentIndex(k);

        		// then we determine the component equivalence class number and add it to the queue
        		int eqClassNumber = moltype->getEquivalenceClassNumber(k);
        		symmetricSitesNotUsed.at(eqClassNumber).push(compName);
        	}
        }


		// END building the symmetric component list that we need to consider
        // /////////////////////////////////////////////////////////////////////////////


		//Loop through the components of the molecule in order to remember state values
		TiXmlElement * pListOfComp = pMol->FirstChildElement("ListOfComponents");
		if(pListOfComp)
		{
			TiXmlElement *pComp;
			for ( pComp = pListOfComp->FirstChildElement("Component");
					pComp != 0;  pComp = pComp->NextSiblingElement("Component") )
			{

				//Get the basic components of this molecule (ignore any bonds)
				string compId, compName, compStateValue;
				int componentIndex, stateValueIndex;

				if( !pComp->Attribute("id") || !pComp->Attribute("name") || !pComp->Attribute("numberOfBonds") )
				{
					cerr << "!!!Error.  Invalid 'Component' tag found when creating '" << molUid
					     << "' of pattern '"<< patternName << "'. Quitting." << endl;
					return false;
				}

				compId   = pComp->Attribute("id");
				compName = pComp->Attribute("name");

				// we need to make sure this isn't a symmetric component
				if(moltype->isEquivalentComponent(compName))
				{
					int eqClass = moltype->getEquivalencyClassNumber(compName);
					if (symmetricSitesNotUsed.at(eqClass).size()>0) {
						compName = (symmetricSitesNotUsed.at(eqClass)).front();
						(symmetricSitesNotUsed.at(eqClass)).pop();
					} else {
						cerr <<"In NFinput::readProductMolecule(...): some symmetric components were specified more times than they were originally declared!"<<endl;
						cerr <<"This must be an error in BioNetGen, as all molecules to be created must have all component sites specified!\n\n"<<endl;
						return false;
					}
				}

				// Add empty component site to the templateMolecule
				tempmol->addEmptyComponent( compName );

				// Construct a component object for ths site
				component c_site(tempmol,compName);
				comps.insert(pair <string, component> (compId,c_site));

				// Read in a state, if it is in fact a state
				if(pComp->Attribute("state"))
				{
					compStateValue = pComp->Attribute("state");

					//Make sure the given state is allowed
					if( isRelativeProductStateAnnotation(pComp, moltype) )
					{
						// The StateChange operation applies PLUS/MINUS.
						continue;
					}
					if( allowedStates.find(molName+"_"+compName+"_"+compStateValue)==allowedStates.end() )
					{
						cerr << "Attempt to assign invalid component state value '" << compStateValue
						     << "' in product molecule '" << molName << "'.  Quitting now." << endl;
						return false;
					}

					// State is a valid allowed state: get component index
					componentIndex  = moltype->getCompIndexFromName(compName);
					// Get state value index
					stateValueIndex = allowedStates.find(molName+"_"+compName+"_"+compStateValue)->second;
					// Push onto component states vector
					component_states.push_back( pair <int,int> (componentIndex, stateValueIndex) );

					// add component state value constraint to the template molecule
					tempmol->addComponentConstraint( compName, compStateValue );
				}

			} //end loop over components

		} //end if statement for compenents to exist


		// //// quick check to see if we used up all symmetric component sites
		for(unsigned int i=0; i<symmetricSitesNotUsed.size(); i++) {
			if(symmetricSitesNotUsed.at(i).size()>0) {
				cerr <<"In NFinput::readProductMolecule(...): some symmetric components exist, but were not defined!"<<endl;
				cerr <<"This must be an error in BioNetGen, as all molecules to be created must have all component sites specified!\n\n"<<endl;
				return false;
			}
		}






		// don't forget:  add molecule creator to list
		moleculeCreatorsList.push_back( new MoleculeCreator( tempmol, moltype, component_states, comp ) );

		// return the templateMolecule
		return true;
	}
	catch (...)
	{
		//Here's our final catch all!
		return false;
	}


	return false;
}




int NFinput::readTemplatePattern(
		TiXmlElement * pListOfMol,
		System * s,
		map <string,int> &allowedStates,
		string patternName,
		map <string , TemplateMolecule *> &templates,
		map <string, component> &comps,
		map <string, component> &symMap,
		bool verbose,
		Compartment *defaultCompartment)
{
	if (!resolvePatternCompartment(pListOfMol->Parent(), s, defaultCompartment)) return 0;
	try {

		//A vector to hold each template molecule as we compose the entire template molecule
		vector < TemplateMolecule * > tMolecules;

		//Maps that map binding site ids into a molecule location in the molecules vector
		//and the name of the binding site
		map <string, string> bSiteSiteMapping;
		map <string, int> bSiteMolMapping;

		//vectors that keep track of the states and thier specified values as we create the templates
		vector <string> stateName;
		vector <double> stateValue;

		vector <string> emptyBondSite;
		vector <string> occupiedBondSite;

		//An iterator
		vector <string>::iterator strVecIter;

		// Now loop through the molecules in the list
		TiXmlElement *pMol;
		bool foundTrash = false;
		for ( pMol = pListOfMol->FirstChildElement("Molecule"); pMol != 0; pMol = pMol->NextSiblingElement("Molecule"))
		{
			//First get the type of molecule and retrieve the moleculeType object from the system
			string molName, molUid;
			if(!pMol->Attribute("name") || ! pMol->Attribute("id")) {
				cerr<<"!!!Error.  Invalid 'Molecule' tag found when creating pattern '"<<patternName<<"'. Quitting"<<endl;
				return 0;
			} else {
				molName = pMol->Attribute("name");
				molUid = pMol->Attribute("id");
			}

			//Generate an error for any null or trash molecule
			if(molName=="Null" || molName=="NULL" || molName=="null") {
				// cerr<<"\n\nError!  You cannot include a 'null' molecule in any reactant or observable pattern!"<<endl;
				// cerr<<"Null is a keyword in NFsim used for degradation, so cannot be used.  Check your"<<endl;
				// cerr<<"rules and patterns and remove any usage of 'Null' or 'null' or 'NULL'."<<endl;
				// exit(1);
				if(verbose) cout<<"\t\t\tSkipping a null molecule in species declaration"<<endl;
				foundTrash=true;
				continue;
			}
			if(molName=="Trash" || molName=="TRASH" || molName=="trash") {
				// cerr<<"\n\nError!  You cannot include a 'trash' molecule in any reactant or observable pattern!"<<endl;
			    // cerr<<"Trash is a keyword in NFsim used for degradation, so cannot be used.  Check your"<<endl;
			    // cerr<<"rules and patterns and remove any usage of 'Trash' or 'trash' or 'TRASH'."<<endl;
				// exit(1);
				if(verbose) cout<<"\t\t\t\tskipping a trash molecule in product pattern..."<<endl;
				foundTrash=true;
				continue;
			}

			//Get the moleculeType and create the actual template
			MoleculeType *moltype = s->getMoleculeTypeByName(molName);
			TemplateMolecule *tempmol = new TemplateMolecule(moltype);

			// Check for compartment constraint
			if (pMol->Attribute("compartment")) {
				string compartmentId = pMol->Attribute("compartment");
				Compartment * c = s->getCompartment(compartmentId);
				if (c) {
					tempmol->setCompartment(c);
				} else {
					cerr << "!!!Error. Pattern '" << patternName << "' refers to unknown compartment '" << compartmentId << "' in molecule '" << molUid << "'. Quitting" << endl;
					return 0;
				}
			} else if (defaultCompartment != NULL) {
				// Species-level Pattern/@compartment (e.g. `@EC:A()`): an explicit
				// Molecule/@compartment keeps precedence (molecule wins, as in the
				// direct AST/compiled lowering); otherwise inherit the default.
				tempmol->setCompartment(defaultCompartment);
			}
			if(verbose) cout<<"\t\t\t\tIncluding Molecule of type: "<<molName<<" with local id: " << molUid<<endl;

			//Create a comp element that matches onto this molecule so we can retrieve
			//any pointers to this molecule (for instance, to allow deletion of this molecule)
			component c(tempmol,"");
			comps.insert(pair <string, component> (molUid,c));

			//Loop through the components of the molecule in order to set state values
			TiXmlElement *pListOfComp = pMol->FirstChildElement("ListOfComponents");
			if(pListOfComp)
			{
				TiXmlElement *pComp;
				for ( pComp = pListOfComp->FirstChildElement("Component"); pComp != 0; pComp = pComp->NextSiblingElement("Component"))
				{
					//Get the basic components of this molecule
					string compId, compName, compBondCount;
					if(!pComp->Attribute("id") || !pComp->Attribute("name") || !pComp->Attribute("numberOfBonds")) {
						cerr<<"!!!Error.  Invalid 'Component' tag found when creating '"<<molUid<<"' of pattern '"<<patternName<<"'. Quitting"<<endl;
						return 0;
					} else {
						compId = pComp->Attribute("id");
						compName = pComp->Attribute("name");
						compBondCount = pComp->Attribute("numberOfBonds");
					}

					//Set up basic component info so we can go back to it if need be...
					component c(tempmol,compName);
					comps.insert(pair <string, component> (compId,c));

					//////////////////////////////////////////////////////
					//////////////////////////////////////////////////////
					// Handle equivalent components off reaction center differently
					// it is off reaction center if 1) it is an eq component and 2) it is not in the symMap
					if(symMap.find(compId)==symMap.end() && moltype->isEquivalentComponent(compName)) {
						int stateConstraint = -1;
						if(pComp->Attribute("state")) {
							string compStateValue = pComp->Attribute("state");
							if(compStateValue!="*" && compStateValue!="?") {
								if(isRelativeProductStateAnnotation(pComp, moltype)) {
									// The StateChange operation applies PLUS/MINUS.
								} else if(allowedStates.find(molName+"_"+compName+"_"+compStateValue)==allowedStates.end()) {
									cerr<<"You are trying to give a pattern of type '"<<molName<<"', but you gave an "<<endl;
									cerr<<"invalid state! The state you gave was: '"<<compStateValue<<"'.  Quitting now."<<endl;
									return 0;
								} else {
									//State is a valid allowed state, so push it onto our list
									stateConstraint = allowedStates.find(molName+"_"+compName+"_"+compStateValue)->second;
								}
							}
						}

						//Check it as a binding site...
						int bondConstraint = TemplateMolecule::NO_CONSTRAINT;
						if(pComp->Attribute("numberOfBonds")) {
							string numOfBonds = pComp->Attribute("numberOfBonds");
							int numOfBondsInt = -1;

							//const int MUST_BE_OCCUPIED = -2;
							//const int EITHER_WAY_WORKS = -3;
							if(numOfBonds.compare("+")==0) {
								bondConstraint = TemplateMolecule::OCCUPIED;
							} else if(numOfBonds.compare("*")==0) {
								bondConstraint = TemplateMolecule::NO_CONSTRAINT;
							} else if(numOfBonds.compare("?")==0) {
								bondConstraint = TemplateMolecule::NO_CONSTRAINT;
							} else {
								try {
									numOfBondsInt = NFutil::convertToInt(numOfBonds);
								} catch (std::runtime_error e) {
									cerr<<"I couldn't parse the numberOfBonds value when creating pattern: "<<patternName<<endl;
									cerr<<e.what()<<endl;
									return 0;
								}

								if(numOfBondsInt==0) {
									bondConstraint = TemplateMolecule::EMPTY;
								} else if (numOfBondsInt==1) {
									bondConstraint = TemplateMolecule::OCCUPIED;
									bSiteSiteMapping[compId] = compName;
									bSiteMolMapping[compId] = tMolecules.size();
								} else {
									cerr<<"I can only handle a site that has 0 or 1 bonds in pattern: "<<patternName<<endl;
									cerr<<"You gave me "<<numOfBondsInt<<" instead for component "<<compName<<endl;
									return 0;
								}
							}
						}
						tempmol->addSymCompConstraint(compName,compId,bondConstraint,stateConstraint);

					//////////////////////////////////////////////////////
					//////////////////////////////////////////////////////
					//////////////////////////////////////////////////////
					} else {
						//Read in a state, if it is in fact has an associated state
						if(pComp->Attribute("state")) {
							string compStateValue = pComp->Attribute("state");

							//Make sure the given state is allowed (we allow for wildcards...)
							if(compStateValue!="*" && compStateValue!="?") {
								if(isRelativeProductStateAnnotation(pComp, moltype)) {
									// The StateChange operation applies PLUS/MINUS.
								} else if(allowedStates.find(molName+"_"+compName+"_"+compStateValue)==allowedStates.end()) {
									cerr<<"You are trying to give a pattern of type '"<<molName<<"', but you gave an "<<endl;
									cerr<<"invalid state! The state you gave was: '"<<compStateValue<<"'.  Quitting now."<<endl;
									return 0;
								} else {
									//State is a valid allowed state, so push it onto our list
									int stateValueInt = allowedStates.find(molName+"_"+compName+"_"+compStateValue)->second;

									//Make sure we catch symmetric components in the case of a state change...
									component *symC;  //cout<<"state value: "<< compId;
									if(!lookup(symC, compId, comps, symMap)) {
										cerr<<"Could not find the symmetric component when creating a component state, but there\n";
										cerr<<"should have been one!!  I don't know what to do, so I'll quit."<<endl;
										return 0;
									}
									stateName.push_back(symC->symPermutationName);
									stateValue.push_back(stateValueInt);
								}
							}
						}
						//Check it as a binding site...
						if(pComp->Attribute("numberOfBonds")) {
							string numOfBonds = pComp->Attribute("numberOfBonds");
							int numOfBondsInt = -1;

							//Only try to parse this bond as a number if the number
							//of bonds is not the '+' character.  The '+' character implies
							//that the site is occupied without explicitly specifying who it is
							//bound to.  Now also handles the wild card character (implying that
							//it can be bound or unbound - it doesn't matter.
							const int MUST_BE_OCCUPIED = -2;
							const int EITHER_WAY_WORKS = -3;
							if(numOfBonds.compare("+")==0) {
								numOfBondsInt = MUST_BE_OCCUPIED;
							} else if(numOfBonds.compare("*")==0) {
								numOfBondsInt = EITHER_WAY_WORKS;
							} else if(numOfBonds.compare("?")==0) {
								numOfBondsInt = EITHER_WAY_WORKS;
							} else {
								try {
									numOfBondsInt = NFutil::convertToInt(numOfBonds);
								} catch (std::runtime_error e) {
									cerr<<"I couldn't parse the numberOfBonds value when creating pattern: "<<patternName<<endl;
									cerr<<e.what()<<endl;
									return 0;
								}
							}


							//Look up this site in case we have some symmetry going on...
							component *symC;
							if(!lookup(symC, compId, comps, symMap)) {
								cerr<<"Could not find the symmetric component when creating a binding site, but there\n";
								cerr<<"should have been one!!  I don't know what to do, so I'll quit."<<endl;
								return 0;
							}

							if(numOfBondsInt==MUST_BE_OCCUPIED) {
								occupiedBondSite.push_back(symC->symPermutationName);
							} else if(numOfBondsInt==EITHER_WAY_WORKS) {
								//add nothing if either way works of course!  There
								//is no constraint (the two ways are either bonded or not bonded)
							} else if(numOfBondsInt==0) {
								emptyBondSite.push_back(symC->symPermutationName);
							} else if (numOfBondsInt==1) {
								bSiteSiteMapping[compId] = symC->symPermutationName;
								bSiteMolMapping[compId] = tMolecules.size();
							} else {
								cerr<<"I can only handle a site that has 0 or 1 bonds in pattern: "<<patternName<<endl;
								cerr<<"You gave me "<<numOfBondsInt<<" instead for component "<<compName<<endl;
								return 0;
							}
						}

					} // end if statement over symmetric components
					//////////////////////////////////////////////////////
					//////////////////////////////////////////////////////
					//////////////////////////////////////////////////////

				} //end loop over components
			} //end if statement for compenents to exist

			//Loop through the states and set the constraints we need to set
			int k=0;
			for(strVecIter = stateName.begin(); strVecIter != stateName.end(); k++, strVecIter++ )
			{
				tempmol->addComponentConstraint(*strVecIter,(int)stateValue.at(k));
			}
			for(strVecIter = emptyBondSite.begin(); strVecIter != emptyBondSite.end(); strVecIter++ )
			{
				tempmol->addEmptyComponent(*strVecIter);
			}
			for(strVecIter = occupiedBondSite.begin(); strVecIter != occupiedBondSite.end(); strVecIter++ )
			{
				tempmol->addBoundComponent(*strVecIter);
			}




			//Update our data storage with the new template and empty out the things we don't need
			templates.insert(pair <string, TemplateMolecule *> (molUid,tempmol));
			tMolecules.push_back(tempmol);
			stateName.clear();
			stateValue.clear();
			emptyBondSite.clear();
			occupiedBondSite.clear();
		}

		//Here is where we add the bonds to the template molecules in the pattern
		TiXmlElement *pListOfBonds = pListOfMol->NextSiblingElement("ListOfBonds");
		if(pListOfBonds)
		{
			//First get the information on the bonds in the complex
			TiXmlElement *pBond;
			for ( pBond = pListOfBonds->FirstChildElement("Bond"); pBond != 0; pBond = pBond->NextSiblingElement("Bond"))
			{
				//First, grab the bond information that we need to set things up
				string bondId, bSite1, bSite2;
				if(!pBond->Attribute("id") || !pBond->Attribute("site1") || !pBond->Attribute("site2")) {
					cerr<<"!! Invalid Bond tag for pattern: "<<patternName<<".  Quitting."<<endl;
					return 0;
				} else {
					bondId = pBond->Attribute("id");
					bSite1 = pBond->Attribute("site1");
					bSite2 = pBond->Attribute("site2");
				}


				//Get the information on this bond that tells us which molecules to connect
				try {




					//First look up the info from the component maps
					auto it_site1 = bSiteSiteMapping.find(bSite1);
					auto it_site1_mol = bSiteMolMapping.find(bSite1);
					auto it_site2 = bSiteSiteMapping.find(bSite2);
					auto it_site2_mol = bSiteMolMapping.find(bSite2);
					if(		it_site1!=bSiteSiteMapping.end() &&
							it_site1_mol!=bSiteMolMapping.end() &&
							it_site2!=bSiteSiteMapping.end() &&
							it_site2_mol!=bSiteMolMapping.end()
							) {

						string bSiteName1 = it_site1->second;
						int bSiteMolIndex1 = it_site1_mol->second;
						string bSiteName2 = it_site2->second;
						int bSiteMolIndex2 = it_site2_mol->second;
						TemplateMolecule::bind(tMolecules.at(bSiteMolIndex1),bSiteName1.c_str(),bSite1,
								tMolecules.at(bSiteMolIndex2),bSiteName2.c_str(),bSite2);

						//Erase the bonds to make sure we don't add them again
						bSiteSiteMapping.erase(it_site1);
						bSiteMolMapping.erase(it_site1_mol);
						bSiteSiteMapping.erase(it_site2);
						bSiteMolMapping.erase(it_site2_mol);
					} else {

						cerr<<"here"<<endl;
						cerr<<"!!!!Invalid site value for bond: '"<<bondId<<"' when creating pattern '"<<patternName<<"'. "<<endl;
						cerr<<"This may be caused because you are adding two bonds to one binding site or because you listed"<<endl;
						cerr<<"a binding site at the end of the pattern that does not exist.  Quitting"<<endl;
						return 0;
					}
				} catch (exception& e) {

					cerr<<e.what()<<endl;

					cerr<<"now here"<<endl;

					cerr<<"!!!!Invalid site value for bond: '"<<bondId<<"' when creating pattern '"<<patternName<<"'. "<<endl;
					cerr<<"This may be caused because you are adding two bonds to one binding site or because you listed"<<endl;
					cerr<<"a binding site at the end of the pattern that does not exist.  Quitting"<<endl;
					return 0;
				}
			}
		}

		//Now, we have to loop through all the bonds that we did not explicitly use, but that we set to bonded
		//this must be a constraint on our pattern.
		try {
			map<string,string>::iterator strMapit;
			for(strMapit = bSiteSiteMapping.begin(); strMapit != bSiteSiteMapping.end(); strMapit++ ) {
				string bSiteId = (*strMapit).first;
				string bSiteName = (*strMapit).second;
				int bSiteMolIndex = bSiteMolMapping.find(bSiteId)->second;

				//skip symmetric sites here, because we already considered them earlier...
				if(tMolecules.at(bSiteMolIndex)->getMoleculeType()->isEquivalentComponent(bSiteName.c_str())) {
					continue;
				}

				tMolecules.at(bSiteMolIndex)->addBoundComponent(bSiteName);
			}
		} catch (exception& e) {
			cerr<<"Something went wacky when I was parsing pattern '"<<patternName<<"'."<<endl;
			cerr<<"It happened as I was trying to add an occupied binding site to a template molecule."<<endl;
			return 0;
		}



		//Now we have to find disjointed sets - that is whenever we have a Template
		//Molecule that is connected, but not explicitly through bonds, we have to
		//connect them via the connectedTo specification


		vector <vector <TemplateMolecule *> > sets;
		vector <int> uniqueSetId;
		int setCount = TemplateMolecule::getNumDisjointSets(tMolecules,sets,uniqueSetId);


		if(setCount>1) {
			// This is a product pattern, and BioNetGen writes one like this for
			// any rule that deletes a bond and joins its products with ".", as
			// in A(x!1).B(x!1) -> A(x).B(x): the products stay in one complex
			// through bonds the rule does not mention.  A product pattern is
			// never matched against molecules, so it needs no complex bookkeeping
			// and earns no warning.  Switching bookkeeping on here would also
			// come too late: see modelNeedsComplexBookkeepingForPatterns().

			//Add the connected-to connections
			int tm1=0; int tm2=0;

			//connect them in order, 0 to 1, then 1 to 2, then 2 to 3...
			for(int cSet=0; cSet<(setCount-1); cSet++) {

				for(unsigned int i=0; i<tMolecules.size(); i++) {
					if(uniqueSetId.at(i)==cSet) { tm1=i; break; }
				}
				for(unsigned int i=0; i<tMolecules.size(); i++) {
					if(uniqueSetId.at(i)==(cSet+1)) { tm2=i; break; }
				}
				int ctIndex1=tMolecules.at(tm1)->getN_connectedTo();
				int ctIndex2=tMolecules.at(tm2)->getN_connectedTo();
				tMolecules.at(tm1)->addConnectedTo(tMolecules.at(tm2),ctIndex2);
				tMolecules.at(tm2)->addConnectedTo(tMolecules.at(tm1),ctIndex1);
			}





		}

		//Grab the first template molecule from the list, and arbitrarily set this as the root
		if(tMolecules.empty()){			
			if(foundTrash) {
				if(verbose) cout<<"\t\t\t\tWarning: Pattern '"<<patternName<<"' contains only Trash or Null molecules and will be ignored."<<endl;
				return 1;
			}
			cerr<<"You have a pattern named "<<patternName<<" that doesn't include any actual patterns!  (Or I just couldn't find any)"<<endl;
			cerr<<"Therefore, I see no other choice than to quit until you fix the problem."<<endl;
			return 0;
		}

		tMolecules.clear();
		bSiteMolMapping.clear();
		bSiteSiteMapping.clear();

		return 1;
	} catch (...) {
		//Here's our final catch all!
		return 0;
	}

	return 1;
}
