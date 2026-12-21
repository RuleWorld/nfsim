


#include "NFcore.hh"
#include "compartment.hh"
#include <unordered_set>


using namespace std;
using namespace NFcore;



ReactionClass::ReactionClass(string name, double baseRate, string baseRateParameterName, TransformationSet *transformationSet, System *s)
{
	this->system=s;
	this->tagged = false;
	this->useRuleMonkey = false;
	this->useConnectivity = false;
	this->directProductMolecules = 0;

	totalRateFlag=false;
	isDimerStyle=false;
	//Setup the basic properties of this reactionClass
	this->name = name;
	this->baseRate = baseRate;
	this->baseRateParameterName=baseRateParameterName;
	this->fireCounter = 0;
	this->a = 0;
	this->volumeConversionFactor = 1.0;
	this->traversalLimit = ReactionClass::NO_LIMIT;
	this->transformationSet = transformationSet;
	this->productComponentsTruncated = false;


	//Set up the template molecules from the transformationSet
	this->n_reactants   = transformationSet->getNreactants();
	this->n_mappingsets = transformationSet->getNmappingSets();
    this->reactantTemplates = new TemplateMolecule *[n_reactants];
	vector <TemplateMolecule*> tmList;
	vector <int> hasMapGenerator;
	for(unsigned int r=0; r<n_reactants; r++)
	{
		//The main reactant should be the one that is getting modified...
		//In other words, we select the reactant that has at least one map generator, and
		//to minimize mistakes, with the least sym sites...
		TemplateMolecule *curTemplate = transformationSet->getTemplateMolecule(r);
		TemplateMolecule::traverse(curTemplate,tmList,TemplateMolecule::FIND_ALL);

		//First, single out all the templates that have at least one map generator.
		//A template whose map generators are all tags, or context (a molecule
		//the rule leaves as it is), is passed over if another one is changed by
		//the rule: matches are kept, and told apart, per head molecule, so a
		//tagged molecule that two matches share, such as B in
		//A(b!1,s~0).B%x(a!1) when A has two b sites, would hold each of them
		//(#165).  Matches of a molecule the rule changes are told apart by it.
		for(int pass=0; pass<2 && hasMapGenerator.empty(); pass++) {
			for(unsigned int i=0, n=tmList.size(); i<n; i++) {
				if(pass==0 ? tmList.at(i)->hasChangeMapGenerator()
				           : tmList.at(i)->getN_mapGenerators()>0) {
					hasMapGenerator.push_back(i);
				}
			}
		}

		//Find the one with the least sym comp bonds...
		int minSymSites = 999999;
		for(unsigned int k=0, n=hasMapGenerator.size(); k<n; k++) {
			if(tmList.at(hasMapGenerator.at(k))->getN_symCompBonds()<minSymSites) {
				curTemplate = tmList.at(hasMapGenerator.at(k));
				minSymSites = curTemplate->getN_symCompBonds();
			}
		}

		reactantTemplates[r] = curTemplate;

		//compareAll() needs to know where a match can go more than one way
		bool mayFork = false;
		for(unsigned int i=0, n=tmList.size(); i<n; i++) {
			tmList.at(i)->findSymCompForks();
			if(tmList.at(i)->mayFork()) mayFork = true;
		}
		reactantMayFork.push_back(mayFork);
		tmList.clear(); hasMapGenerator.clear();
	}
	mappingSet = new MappingSet *[n_mappingsets];



	/* create blank mappingSets for the added molecules. These will be used
	 * to hold mappings to added molecules, which is useful for rules that create
	 *  molecules and then perform other transformations.  --Justin, 1Mar2011
	 */
	for ( unsigned int r = n_reactants; r < n_mappingsets; ++r )
	{
		mappingSet[r] = transformationSet->generateBlankMappingSet(r,0);
	}



	//Here, if we identify that there are disjoint sets in this pattern, from
	//the connected-to syntax, then we have to flag the ones that we actually
	//have to traverse down...
	for(unsigned int r=0; r<n_reactants; r++)
	{
		tmList.clear();

		// Get the connected set of molecules
		TemplateMolecule *curTemplate = reactantTemplates[r];
		TemplateMolecule::traverse(curTemplate,tmList,TemplateMolecule::FIND_ALL);

		//Label the unique sets, and only continue if we have more than one set
		vector <vector <TemplateMolecule *> > sets;
		vector <int> uniqueSetId;
		int setCount = TemplateMolecule::getNumDisjointSets(tmList,sets,uniqueSetId);
		if(setCount<=1) continue;


		//count the number of map generators (rxn centers) in each set
		vector <int> numMapGenerators;
		for(int s=0; s<setCount; s++) { numMapGenerators.push_back(0); }

		int curTemplateSetId = -1;
		for(unsigned int t=0, n=tmList.size(); t<n; t++) {
			if(tmList.at(t)==curTemplate) {
				curTemplateSetId = uniqueSetId.at(t);
			}
			int n_maps = numMapGenerators.at(uniqueSetId.at(t));
			numMapGenerators.at(uniqueSetId.at(t)) = n_maps+tmList.at(t)->getN_mapGenerators();
		}



		//Lets rearrange the connected-to elements so that the one head is listed as
		//connected to all other molecules.  This will better suit our needs.

		// first, clear out the old connections
		for(unsigned int i=0, n=tmList.size(); i<n; i++) {
			tmList.at(i)->clearConnectedTo();
		}

		// add back the connections, but always through the head template
		int rxnCenterSets = 1;
		int curSet=0;
		for(unsigned int i=0, n=uniqueSetId.size(); i<n; i++) {
			if(uniqueSetId.at(i)==curTemplateSetId) {
				if(curSet==curTemplateSetId) curSet++;
				continue;
			}
			if(uniqueSetId.at(i)==curSet) {
				bool otherHasRxnCenter = false;
				if(numMapGenerators.at(curSet)>0) {
					otherHasRxnCenter=true;
					rxnCenterSets++;
				}
				TemplateMolecule *otherTemplate = tmList.at(i);
				int ctIndex1=curTemplate->getN_connectedTo();
				int ctIndex2=otherTemplate->getN_connectedTo();
				curTemplate->addConnectedTo(otherTemplate,ctIndex2,otherHasRxnCenter);
				otherTemplate->addConnectedTo(curTemplate,ctIndex1);
				curSet++;
			}
		}

		if(rxnCenterSets>2) {
			cout.flush();
			cerr<<"\n\n   Error in Reaction Rule: "<<name<<endl;
			cerr<<"   You created a reaction with a pattern that includes the connected-to\n";
			cerr<<"   syntax (ie: A().B()).  You included 3 or more disjoint sets of molecules\n";
			cerr<<"   where there are more than 2 sets with rxn centers.  This may work ok, \n";
			cerr<<"   but you really shouldn't ever do something this crazy, so I'm just going\n";
			cerr<<"   to stop you now.  Goodbye.\n"<<endl;
			exit(1);
		}




		//Finally, clear out the data structures.
		for(unsigned int i=0, n=sets.size(); i<n; i++) sets.at(i).clear();
		sets.clear(); uniqueSetId.clear();
		numMapGenerators.clear();
	}


	//Check here to see if we have molecule types that are the same across different reactants
	//Because if so, we will give a warning
	if(n_reactants>2) cerr<<"Warning!! You created a reaction ("<< name <<") that has more than 2 reactants.  This has not been extensively tested!"<<endl;

	if(n_reactants==2)
	{	//If the reactants are of the same type, then we have to make a few special considerations
		if(reactantTemplates[0]->getMoleculeType()==reactantTemplates[1]->getMoleculeType())
		{
			cout<<endl;
			cout<<"Warning! You have a binding rxn (" << name << ") that allows a moleculeType to bind another of the same type."<<endl;
			cout<<"Make sure that is correct, because this can potentially make long polymers or large aggregates."<<endl;
			cout<<endl;
		}
	}

	// Correct the rate for reaction center symmetry.  Note that these all assign
	// through 'this->': the constructor argument 'baseRate' shadows the member,
	// and the member was copied from it above, so scaling the argument here would
	// discard the correction.  Only rate laws that route through setBaseRate()
	// (which applies the factor itself) used to recover it; every other rate law
	// -- global function, local function (DOR), function product, MM -- is
	// constructed with baseRate=1 and never calls setBaseRate, so a symmetric
	// rule fired at 1/symmetryFactor times its intended rate (2x for a homodimer).
	if ( this->transformationSet->usingSymmetryFactor() )
	{	// new general method for handling reaction center symmetry
		this->baseRate *= this->transformationSet->getSymmetryFactor();
	}
	else
	{	// old method for handling symmetric binding and unbinding
		if(n_reactants==2)
		{
			//If the binding is symmetric
			if(transformationSet->hasSymBindingTransform()) {
				cout<<endl;
				cout<<"Warning! You have an binding rxn (" << name << ") that is symmetric."<<endl;
				cout<<"Make sure that is correct."<<endl;

				cout<<endl;
				this->baseRate = this->baseRate*0.5;  //We have to correct the rate to get the proper factor
				isDimerStyle=true;
			}
		}
		if(n_reactants==1)
		{
			if(transformationSet->hasSymUnbindingTransform())
			{
				cout<<endl;
				cout<<"Warning! You have an unbinding rxn (" << name << ") that is symmetric."<<endl;
				cout<<"Make sure that is correct."<<endl;
				cout<<endl;
				this->baseRate = this->baseRate*0.5;  //We have to correct the rate to get the proper factor
				isDimerStyle=true;
			}
		}
	}


	onTheFlyObservables=true;


	// check for population type reactants
	isPopulationType = new bool[n_reactants];
	matchOncePerReactant = new bool[n_reactants];
	contextCountsPerComplex = new bool[n_reactants];
	deletesWholeComplex = new bool[n_reactants];
	for( unsigned int i=0; i < n_reactants; ++i )
	{
		isPopulationType[i] = reactantTemplates[i]->getMoleculeType()->isPopulationType();
		matchOncePerReactant[i] = false;
		contextCountsPerComplex[i] = false;
		deletesWholeComplex[i] = transformationSet->deletesWholeSpecies(i);
	}

	// Count a reactant the rule never transforms once per complex, as BNG does.
	//
	// BNG gives a pure context pattern one reaction instance per matching complex
	// no matter how many molecules inside it match, because the reaction produced
	// does not depend on which embedding was chosen -- same reactants, same
	// products, same transformation.  Verified against BNG's generated network for
	// a homodimer, a single subunit of that homodimer, a heterodimer, and a
	// scaffold holding two *distinguishable* copies: all four get a bare rate
	// constant.  A pattern the rule does transform is different and is left alone
	// here: binding one of a homodimer's two sites really is two reactions, and
	// BNG emits the factor of two for it.
	//
	// Only meaningful while complexes are tracked; see contextCountsPerComplex.
	if( system->isUsingComplex() )
	{
		for( unsigned int i=0; i < n_reactants; ++i )
		{
			if( isPopulationType[i] ) continue;
			contextCountsPerComplex[i] = transformationSet->isPureContextReactant(i);
		}
	}


	// calculate discrete count corrections for symmetric population reactants
	//  e.g. number of reactant pairs = A*(A-1)/2.  Note that the factor of two
	//  is part of the symmetry factor above.
	identicalPopCountCorrection = new int[n_reactants];
	for ( int i=0; i < (int)n_reactants; ++i )
	{
		identicalPopCountCorrection[i] = 0;
		if ( isPopulationType[i] )
		{
			for ( int j=i-1; j >= 0; --j )
			{
				if ( reactantTemplates[i]->getMoleculeType() == reactantTemplates[j]->getMoleculeType() )
				{
					identicalPopCountCorrection[i] = identicalPopCountCorrection[j] + 1;
					break;
				}
			}
		}
	}
}


void ReactionClass::appendConnectedRxn(ReactionClass * rxn) {
	this->connectedReactions.push_back(rxn);
}

bool ReactionClass::hasDisjointReactantPattern() const {
	for (unsigned int i=0, n=allReactantTemplates.size(); i<n; i++) {
		if (allReactantTemplates[i]->getN_connectedTo() > 0) return true;
	}
	return false;
}

bool ReactionClass::dependsOnComplexMembership() const {
	// A pattern such as A().B() matches only molecules in the same complex.
	if (hasDisjointReactantPattern()) return true;
	// A reactant counted once per complex (a reactant the rule never transforms
	// while complexes are tracked) changes count whenever complexes split or
	// join.  MatchOnce stays here as before, although fire() now brings it to
	// once per complex as the rule fires rather than in the count.
	for (unsigned int i=0; i<n_reactants; i++) {
		if (matchOncePerReactant[i] || contextCountsPerComplex[i]) return true;
	}
	return false;
}

bool ReactionClass::dependsOnComplexTopology() const {
	// RuleMonkey 3.x does not enumerate pair-level product-side topology checks
	// inside update_a(); those are enforced at fire time via checkMolecularity().
	return false;
}

bool ReactionClass::hasMoveConnectedTransform() const {
	return transformationSet->hasMoveConnectedTransform();
}

bool ReactionClass::lacksConnectivityTemplates() const {
	// Energy-pattern reactions are built without recording their templates.
	return n_reactants > 0 && allReactantTemplates.empty();
}

bool ReactionClass::isReactionConnected(ReactionClass * rxn) {
	// Without templates nothing can be compared, so assume a connection.
	if (this->lacksConnectivityTemplates() || rxn->lacksConnectivityTemplates())
		return true;

	// Deleting a molecule out of a complex frees the sites its partners were
	// bound to, and MoveConnected changes the compartment of every molecule in
	// the complex. Those molecules are reached only by traversal and need not
	// appear in this rule's patterns, so no template comparison finds the
	// rules that match them.
	if (this->transformationSet->changesUnmappedMolecules()) return true;

	// Splitting or joining complexes, or adding or removing molecules, changes
	// matches and counts that depend on complex membership, whatever
	// components the rules touch.
	if (this->transformationSet->canChangeComplexMembership() &&
			rxn->dependsOnComplexMembership()) return true;
	if (this->transformationSet->hasTopologyChangingTransform() &&
			rxn->dependsOnComplexTopology()) return true;

	// First check if any of the operations share MoleculeType and components with
	// one of the reactant templates of rxn.
	if (this->transformationSet->checkConnection(rxn)) return true;

	// Full membership refresh revisits every explicit reactant template in the
	// fired rule. Require component overlap for basic rates (nfsim#107).
	for (unsigned int i=0, n=allReactantTemplates.size(); i<n; i++) {
		if (rxn->isTemplateCompatibleWithSharedComponent(allReactantTemplates[i])) return true;
	}

	// Product templates can create new compatible mappings, including for
	// rules with no reactants (basicModels/v26).
	for (unsigned int i=0, n=allProductTemplates.size(); i<n; i++) {
		if (rxn->isTemplateCompatibleWithSharedComponent(allProductTemplates[i])) return true;
	}
	return false;
}

void ReactionClass::updateListMatches(Molecule *m, unsigned int reactantPos,
		ReactantList *rl, int rxnIndex)
{
	uint64_t savedMutationGen = rl->getMutationGen();
	bool anyRealChange = false;
	MappingIdSet deleteMs = m->getRxnListMappingSet(rxnIndex);
	comparisonResult = reactantTemplates[reactantPos]->compareAll(m,rl,symmetricMappingSet);
	for(vector<MappingSet *>::iterator it=symmetricMappingSet.begin(); it!=symmetricMappingSet.end(); ++it) {
		//If m already holds this match, keep that one
		int held = -1;
		for(MappingIdSet::iterator old=deleteMs.begin(); old!=deleteMs.end(); ++old) {
			if(MappingSet::checkForEquality(*it,rl->getMappingSet(*old))) {
				held = *old;
				break;
			}
		}
		if(held>=0) {
			//The molecules its tags and context name may have changed since: take
			//them from the match just found.  MoveConnected, for one, moves the
			//molecules of the complex that the match does not name
			MappingSet *keep = rl->getMappingSet(held);
			for(unsigned int i=0; i<keep->getNumOfMappings(); i++) {
				keep->set(i,(*it)->get(i)->getMolecule());
			}
			deleteMs.erase(held);
			rl->removeMappingSet((*it)->getId());
		} else {
			m->setRxnListMappingId(rxnIndex,(*it)->getId());
			anyRealChange = true;
		}
	}
	for(MappingIdSet::iterator old=deleteMs.begin(); old!=deleteMs.end(); ++old) {
		rl->removeMappingSet(*old);
		m->deleteRxnListMappingId(rxnIndex,*old);
		anyRealChange = true;
	}
	// If no match was added or removed, restore mutationGen so the cached
	// distinct-complex count stays valid (#156).
	if (!anyRealChange) {
		rl->restoreMutationGen(savedMutationGen);
	}
}


void ReactionClass::removeAllMatches(Molecule *m, int rxnIndex, ReactantContainer *rc)
{
	while(m->getRxnListMappingId(rxnIndex)>=0) {
		int id = m->getRxnListMappingId(rxnIndex);
		rc->removeMappingSet(id);
		m->deleteRxnListMappingId(rxnIndex,id);
	}
}


ReactionClass::~ReactionClass()
{
	delete [] reactantTemplates;
	delete transformationSet;
	for ( unsigned int r = n_reactants; r < n_mappingsets; ++r )
	{
		delete mappingSet[r];
	}

	delete [] mappingSet;
	delete [] isPopulationType;
	delete [] matchOncePerReactant;
	delete [] contextCountsPerComplex;
	delete [] deletesWholeComplex;
	delete [] identicalPopCountCorrection;
	delete directProductMolecules;
	connectedReactions.clear();
}

/** Fill the reactant and product templates for inferring reaction connectivity matrix
 * @author Arvind Rasi Subramaniam
 */
void ReactionClass::setAllReactantAndProductTemplates(map <string,TemplateMolecule *> reactants,
					map <string,TemplateMolecule *> products) {
	map <string, TemplateMolecule *>::iterator it;
	// Fill the reactant template pattern
	for (it = reactants.begin(); it != reactants.end(); ++it)
		this->allReactantTemplates.push_back(it->second);
	// Fill the product template pattern
	for (it = products.begin(); it != products.end(); ++it)
		this->allProductTemplates.push_back(it->second);
}


void ReactionClass::setBaseRate(double newBaseRate,string newBaseRateName) {
	if ( this->transformationSet->usingSymmetryFactor() )
	{	this->baseRate = this->transformationSet->getSymmetryFactor() * newBaseRate;   }
	else if (isDimerStyle)
	{	this->baseRate = 0.5 * newBaseRate;   }
	else
	{	this->baseRate = newBaseRate;   }

	this->baseRateParameterName = newBaseRateName;
	update_a();
};


void ReactionClass::resetBaseRateFromSystemParamter() {

	if(this->baseRateExpression || !this->baseRateParameterName.empty()) {
		double parameterRate = this->baseRateExpression
			? this->baseRateExpression()
			: system->getParameter(this->baseRateParameterName);
		if (!std::isfinite(parameterRate) || parameterRate < 0) {
			cerr << "Error: reaction '" << name << "' rate constant";
			if (!this->baseRateParameterName.empty()) {
				cerr << " parameter '" << this->baseRateParameterName << "'";
			}
			if (parameterRate < 0) {
				cerr << " cannot be negative (value: " << parameterRate << "). Quitting." << endl;
			} else {
				cerr << " must be finite (value: " << parameterRate << "). Quitting." << endl;
			}
			exit(1);
		}
		if ( transformationSet->usingSymmetryFactor() ) {
			this->baseRate = transformationSet->getSymmetryFactor() * parameterRate;
		}
		else if (isDimerStyle) {
			this->baseRate = 0.5 * parameterRate;
		}
		else {
			this->baseRate = parameterRate;
		}
		this->baseRate *= reactantVolumeConversionFactor;
		if (reactantVolumeScaling) reactantUnscaledBaseRate = this->baseRate / reactantVolumeConversionFactor;
		if (zeroOrderVolumeScaling && n_reactants == 0) {
			zeroOrderUnscaledBaseRate = this->baseRate;
			this->baseRate = zeroOrderUnscaledBaseRate * volumeConversionFactor;
		}
		this->update_a();
	}
	else if (!appliesVolumeConversionFactor() &&
			zeroOrderVolumeScaling && n_reactants == 0) {
		this->baseRate = zeroOrderUnscaledBaseRate * volumeConversionFactor;
		this->update_a();
	}
	else if (!appliesVolumeConversionFactor() && reactantVolumeScaling) {
		this->baseRate = reactantUnscaledBaseRate * reactantVolumeConversionFactor;
		this->update_a();
	}

}

void ReactionClass::applyZeroOrderVolumeScaling(Compartment *productCompartment) {
	zeroOrderCompartment = productCompartment;
	zeroOrderVolumeScaling = productCompartment != 0;
	refreshZeroOrderVolumeFactor();
	if (!appliesVolumeConversionFactor() && zeroOrderVolumeScaling) {
		// Keep the source parameter name attached so later updates can reapply
		// the current compartment size.
		zeroOrderUnscaledBaseRate = baseRate;
		baseRate = zeroOrderUnscaledBaseRate * volumeConversionFactor;
		update_a();
	}
}

void ReactionClass::refreshZeroOrderVolumeFactor() {
	if (!zeroOrderVolumeScaling || zeroOrderCompartment == 0) return;
	// BioNetGen's Rxn.pm (get_intensive_to_extensive_units_conversion) applies
	// NumberPerQuantityUnit only to reactions of order >= 2; zero-order
	// synthesis scales by the product compartment size alone (RuleWorld/nfsim#185).
	volumeConversionFactor = zeroOrderCompartment->getSize();
}

void ReactionClass::setReactantVolumeCompartments(const vector<Compartment*>& compartments) {
	reactantVolumeCompartments = compartments;
	reactantVolumeScaling = !compartments.empty();
	if (reactantVolumeScaling) reactantUnscaledBaseRate = baseRate;
	refreshReactantVolumeFactor();
}

void ReactionClass::refreshReactantVolumeFactor() {
	if (!reactantVolumeScaling) return;
	double denominator = 1.0;
	for (size_t i = 0; i < reactantVolumeCompartments.size(); ++i) {
		double size = reactantVolumeCompartments[i]->getSize();
		if (system != 0 && system->getNumberPerQuantityUnit() > 0.0)
			size *= system->getNumberPerQuantityUnit();
		if (!std::isfinite(size) || size <= 0.0) return;
		denominator *= size;
	}
	if (!std::isfinite(denominator) || denominator <= 0.0) return;
	reactantVolumeConversionFactor = 1.0 / denominator;
	if (appliesVolumeConversionFactor()) volumeConversionFactor = reactantVolumeConversionFactor;
	else baseRate = reactantUnscaledBaseRate * reactantVolumeConversionFactor;
	// The rate is not computed here.  When the model loads, this runs before
	// the functions a rate law can read are prepared, and every rate is
	// computed afterwards in both cases: a model that loads goes on to
	// System::prepareForSimulation(), and that and the other caller,
	// System::updateSystemWithNewParameters(), end in recompute_A_tot() (#168).
}


/** For use in MoleculeTye::updateRxnMembership
 * @author Arvind Rasi Subramaniam
 */
MoleculeType *ReactionClass::getMoleculeTypeOfReactantTemplate(int pos) const {
	// return reactantTemplates.at(pos)->getMoleculeType();
	return reactantTemplates[pos]->getMoleculeType();
}

bool ReactionClass::isDirectProductMolecule(Molecule *molecule,
		bool compactDirectProducts) const
{
	if (compactDirectProducts)
		return std::find(directProductMoleculeList.begin(),
				directProductMoleculeList.end(), molecule) !=
			directProductMoleculeList.end();
	return directProductMolecules != 0 &&
		directProductMolecules->find(molecule) != directProductMolecules->end();
}


void ReactionClass::printDetails() const {
	cout << name << "  (id=" << this->rxnId << ", baseRate=" << baseRate
			<< ",  a=" << a << ", fired=" << fireCounter << " times )" << endl;
	for (unsigned int r = 0; r < n_reactants; r++) {
		cout << "      -|" << this->getReactantCount(r) << " mappings|\t";
		cout << this->reactantTemplates[r]->getPatternString() << "\n";
	}
	if (n_reactants == 0)
		cout
				<< "      >No Reactants: so this rule either creates new species or does nothing."
				<< endl;
	cout << "\n";
}

void ReactionClass::fire(double random_A_number) {
	this->fire(random_A_number, false);
}

// The matches rooted at molecule m: the mapping sets it holds for the reaction
// list rxnIndex, and the clones a disjoint pattern (A().B()) chains to each of
// them when its second part is transformed too.
static int matchesRootedAt(Molecule *m, int rxnIndex, ReactantContainer *withClones)
{
	const MappingIdSet &ids = m->getRxnListMappingSet(rxnIndex);
	int matches = (int)ids.size();
	if (withClones == 0) return matches;
	for (MappingIdSet::const_iterator id = ids.begin(); id != ids.end(); ++id) {
		MappingSet *ms = withClones->getMappingSet(*id);
		while (ms != 0 && ms->getClonedMapping() != MappingSet::NO_CLONE) {
			++matches;
			ms = withClones->getMappingSet(ms->getClonedMapping());
		}
	}
	return matches;
}

int ReactionClass::countMatchesInComplex(unsigned int reactantIndex, Molecule *m)
{
	// Each match is a mapping set held by the molecule it is rooted at, a
	// molecule of the reactant template's type.  Walk the complex's own member
	// list where complexes are tracked, and its bonds where they are not.
	MoleculeType *mt = reactantTemplates[reactantIndex]->getMoleculeType();
	int rxnIndex = mt->getRxnIndex(this, reactantIndex);
	ReactantContainer *rc = getReactantContainer(reactantIndex);
	ReactantContainer *withClones = (rc != 0 && rc->getHasClonedMappings()) ? rc : 0;
	// A molecule bound to nothing is a complex of its own, and every match is
	// rooted at it.  This is the common case, and the walk below is not needed.
	if (m->getBoundComponentMask() == 0 && m->getMoleculeType()->getNumOfComponents() <= 64)
		return m->getMoleculeType() == mt ? matchesRootedAt(m, rxnIndex, withClones) : 0;
	int matches = 0;
	Complex *c = system->isUsingComplex() ? m->getComplex() : 0;
	if (c != 0) {
		for (list<Molecule *>::const_iterator it = c->complexMembers.begin();
				it != c->complexMembers.end(); ++it) {
			if ((*it)->getMoleculeType() == mt)
				matches += matchesRootedAt(*it, rxnIndex, withClones);
		}
		return matches;
	}
	list<Molecule *> members;
	m->traverseBondedNeighborhood(members, ReactionClass::NO_LIMIT);
	for (list<Molecule *>::const_iterator it = members.begin(); it != members.end(); ++it) {
		if ((*it)->getMoleculeType() == mt)
			matches += matchesRootedAt(*it, rxnIndex, withClones);
	}
	return matches;
}

// AS2023 - Alternative call signature to tell fire call when we are tracking 
// each firing for the rxnlog argument
string ReactionClass::fire(double random_A_number, bool track) {
	fireCounter++;
	struct ProfileScope {
		System *system;
		int rxnId;
		const string *rxnName;
		clock_t start;
		int nullEventsBefore;
		bool enabled;

		ProfileScope(System *s, int id, const string &name)
			: system(s), rxnId(id), rxnName(&name), start(0),
			  nullEventsBefore(System::NULL_EVENT_COUNTER), enabled(false) {
			enabled = system != 0 && system->isProfilingEnabled();
			if (enabled) {
				start = clock();
				system->beginProfileReactionFire(rxnId, *rxnName);
			}
		}

		~ProfileScope() {
			if (enabled) {
				system->recordProfileReactionFire(
					this->rxnId, *rxnName, clock() - start,
					System::NULL_EVENT_COUNTER > nullEventsBefore);
			}
		}
	} profileScope(system, rxnId, name);

	productComponentSizes.clear();
	productComponentsTruncated = false;

	// First randomly pick the reactants to fire by selecting the MappingSets
	this->pickMappingSets(random_A_number);

	// Defensive check: a picked MappingSet can occasionally contain an unmapped entry
	// (null molecule) in edge cases involving internal bond reconnection/symmetry.
	// Treat this as a null event and skip firing to avoid dereferencing null mappings.
	// This has to come before checkMolecularity, which reads the complex of each
	// reactant's first mapped molecule when complex bookkeeping is on.
	for (unsigned int k=0; k<n_reactants; k++) {
		if (mappingSet[k] == 0) {
			++(System::NULL_EVENT_COUNTER);
			return string("");
		}
		Mapping *picked = mappingSet[k]->get(0);
		if (picked == 0 || picked->getMolecule() == 0) {
			++(System::NULL_EVENT_COUNTER);
			return string("");
		}
	}

	// Check reactants for correct molecularity:
	if ( ! transformationSet->checkMolecularity(mappingSet) ) {
		// wrong molecularity!  this is a NULL event
		++(System::NULL_EVENT_COUNTER);
		// AS2023 - we need to return a string now that this can return 
		// an event log if track is true
		return string("");
	}

	/* Compact EnergyPattern binding rules can detect an occupied endpoint
	 * before the generic product/membership pipeline.  This preserves the
	 * transformation's null-event semantics while avoiding all work that
	 * cannot change the state. */
	if (!this->checkPreFireConditions(mappingSet)) {
		++(System::NULL_EVENT_COUNTER);
		return string("");
	}

	// Check reactant-side filters (include_reactants / exclude_reactants).
	for (unsigned int k=0; k<n_reactants; k++) {
		Molecule *mol = mappingSet[k]->get(0)->getMolecule();
		if (!transformationSet->checkReactantFilters(k, mol)) {
			++(System::NULL_EVENT_COUNTER);
			return string("");
		}
	}

	// BioNetGen counts a reactant the rule deletes as a whole species, or one
	// marked MatchOnce, once per complex, however many matches the complex
	// holds (the rule's symmetry factor, in baseRate, still applies).  The
	// propensity counted each of the m matches in the picked complex, across
	// every permutation of a rule split by a symmetric reaction centre, so the
	// pick fires with probability 1/m: the complex is counted once, not m
	// times, and every complex is as likely to be the one picked.  Not under
	// TotalRate, which states the rule's whole rate.  A number is drawn only
	// where a complex holds two or more matches, so a run with none draws the
	// numbers it drew before.
	if (!this->totalRateFlag) {
		for (unsigned int k=0; k<n_reactants; k++) {
			if (!thinsToOncePerComplex(k)) continue;
			Molecule *picked = mappingSet[k]->get(0)->getMolecule();
			int matches = countMatchesInComplex(k, picked);
			if (k < permutationSiblings.size()) {
				for (unsigned int sib=0; sib<permutationSiblings[k].size(); sib++)
					matches += permutationSiblings[k][sib]->countMatchesInComplex(k, picked);
			}
			if (matches < 2) continue;
			if (!canThinToOncePerComplex()) {
				// Only MMRxnClass says no.
				cerr<<"Error!! ReactionRule "<<name<<" has a Michaelis-Menten rate law, and BioNetGen"<<endl;
				cerr<<"  counts its reactant "<<(k+1)<<" once per complex ("
					<<(deletesWholeComplex[k] ? "the rule deletes the whole species" : "MatchOnce")
					<<"), but a complex"<<endl;
				cerr<<"  holds "<<matches<<" matches of that pattern.  NFsim counts each match, and the law is"<<endl;
				cerr<<"  not linear in that count, so it cannot be corrected as the rule fires.  Simulate"<<endl;
				cerr<<"  the network BioNetGen generates for this model instead.  quitting."<<endl;
				exit(1);
			}
			if (system->getRNG().random_int(0, matches) != 0) {
				++(System::NULL_EVENT_COUNTER);
				return string("");
			}
		}
	}


	// Generate the set of possible products that we need to update
	// (excluding new molecules, we'll get those later --Justin).  A compact
	// energy rule can use only its explicitly mapped endpoints when it has
	// already proven that no observable, Type-II function, or indirect
	// membership dependency needs the rest of the bonded complex.
	bool directProductsPrepared = false;
	if (this->canUseDirectProductList()) {
		ProfileTime directProductStart = system->isProfileReactionActive()
			? profileNow() : ProfileTime();
		directProductMoleculeList.clear();
		for (unsigned int msIndex = 0; msIndex < n_mappingsets; ++msIndex) {
			MappingSet *ms = mappingSet[msIndex];
			if (ms == 0) continue;
			for (unsigned int mapIndex = 0;
					mapIndex < ms->getNumOfMappings(); ++mapIndex) {
				Mapping *mapping = ms->get(mapIndex);
				if (mapping == 0 || mapping->getMolecule() == 0) continue;
				Molecule *molecule = mapping->getMolecule();
				if (std::find(directProductMoleculeList.begin(),
						directProductMoleculeList.end(), molecule) ==
						directProductMoleculeList.end())
				{
					directProductMoleculeList.push_back(molecule);
					products.push_back(molecule);
				}
			}
		}
		directProductsPrepared = true;
		if (system->isProfileReactionActive())
			system->recordProfileProductPreparation(
					profileElapsedSeconds(directProductStart),
					static_cast<unsigned long long>(products.size()));
	} else {
		int effectiveTraversalLimit = traversalLimit;
		if ((system->hasSpeciesCompartmentPatterns() ||
				transformationSet->hasMoveConnectedTransform()) &&
				effectiveTraversalLimit < 1000000) {
			effectiveTraversalLimit = 1000000;
		}
		this->transformationSet->getListOfProducts(
				mappingSet, products, effectiveTraversalLimit, &productComponentSizes,
				&productComponentsTruncated);
	}

	// Check product-side filters (include_products / exclude_products) against
	// the transformed product complexes without mutating live system state.
	if (!transformationSet->checkProductFilters(mappingSet)) {
		products.clear();
		++(System::NULL_EVENT_COUNTER);
		return string("");
	}

	// Loop through the products (excluding added molecules) and remove from observables
	//
	// From here until the products are back in their observables, the counts are
	// of no state the system is in, so no rate is computed from them: each update
	// is held and applied once, after (issue #115).
	if (this->onTheFlyObservables) {
		this->system->beginDeferredFiringPropensityUpdates();
		bool profileObservables = system->isProfileReactionActive();
		ProfileTime profileObservablesStart = profileObservables
			? profileNow() : ProfileTime();
		unsigned long long profileObservableMolecules = profileObservables
			? static_cast<unsigned long long>(products.size()) : 0;
		std::unordered_set<int> updatedComplexIds;

		// molecule observables..
		for ( molIter = products.begin(); molIter != products.end(); molIter++ )
			(*molIter)->removeFromObservables();

		// species observables..
		if(system->getNumOfSpeciesObs()>0) {
			// we can find reactant complexes by following mappingSets to target molecules
			int matches = 0;
			Complex * c;
			for ( unsigned int k=0; k<transformationSet->getNreactants(); k++) {
				// get complexID and check if we've already updated that complex
				int complexId = mappingSet[k]->get(0)->getMolecule()->getComplexID();
				if ( updatedComplexIds.insert(complexId).second ) {
					// complex has not been updated, so do it now.
					c = mappingSet[k]->get(0)->getMolecule()->getComplex();
					for(int i=0; i<system->getNumOfSpeciesObs(); i++) {
						matches = system->getSpeciesObs(i)->isObservable(c);
						if (matches > 0) {
							system->getSpeciesObs(i)->subtract(matches);
						}
					}
				}
			}

			// grab added molecules that are represented as populations and remove from observables
			for ( int k=0; k<transformationSet->getNumOfAddMoleculeTransforms(); k++)
			{
				Molecule * addmol = transformationSet->getPopulationPointer((unsigned int)k);
				if ( addmol == NULL ) continue;

				// get complexID and check if we've already updated that complex
				int complexId = addmol->getComplexID();
				if ( updatedComplexIds.insert(complexId).second ) {
					// complex has not been updated, so do it now.
					c = addmol->getComplex();
					for (int i=0; i < system->getNumOfSpeciesObs(); i++) {
						matches = system->getSpeciesObs(i)->isObservable(c);
						if (matches > 0) {
							system->getSpeciesObs(i)->subtract(matches);
						}
					}
				}
			}
		}
		if (profileObservables)
			system->recordProfileObservableRemoval(
					profileElapsedSeconds(profileObservablesStart),
					profileObservableMolecules);
	}

	// Through the MappingSet, transform all the molecules as neccessary
	//  This will also create new molecules, as required.  As a side effect,
	//  deleted molecules will be removed from observables.
	// AS2023 - if tracking is turned on, transform needs a string to build up
	uint64_t topoGenBefore = this->system->getComplexTopologyGeneration();
	string logstr;
	if (this->system->getReactionTrackingStatus()) {
		logstr = this->transformationSet->transform(this->mappingSet, true);
		
	} else {
		logstr = this->transformationSet->transform(this->mappingSet);
	}

	// Add newly created molecules to the list of products
	this->transformationSet->getListOfAddedMolecules(mappingSet,products,traversalLimit);

	// Track molecules that were explicitly mapped by this firing when either
	// connectivity-aware membership or a compact energy reaction may use the
	// endpoint-local membership filter.
	bool trackDirectProducts = useConnectivity || this->usesIncrementalMembership();
	if (trackDirectProducts) {
		indirectMembershipDecisions.clear();
		if (!directProductsPrepared) {
			if (directProductMolecules == 0)
				directProductMolecules = new unordered_set<Molecule *>();
			directProductMolecules->clear();
			for (unsigned int msIndex=0; msIndex<n_mappingsets; msIndex++) {
				MappingSet *ms = mappingSet[msIndex];
				if (ms==0) continue;
				for (unsigned int mapIndex=0; mapIndex<ms->getNumOfMappings(); mapIndex++) {
					Mapping *mapping = ms->get(mapIndex);
					if (mapping==0) continue;
					Molecule *directMol = mapping->getMolecule();
					if (directMol!=0) directProductMolecules->insert(directMol);
				}
			}
		}
		if (this->usesIncrementalMembership()) {
			for (molIter = products.begin(); molIter != products.end(); ++molIter) {
				Molecule *mol = *molIter;
				if (!mol->isAlive() ||
						isDirectProductMolecule(mol, directProductsPrepared))
					continue;
				MoleculeType *mt = mol->getMoleculeType();
				if (indirectMembershipDecisions.find(mt) ==
						indirectMembershipDecisions.end()) {
					indirectMembershipDecisions.emplace(
							mt,
							!system->hasSpeciesCompartmentPatterns() &&
							mt->canSkipIndirectMembership(this));
				}
			}
		}
	}

	// One flag controls all per-fire profiler work below. Without -profile,
	// hot product and local-function loops never enter profiler wrappers.
	bool profileReaction = system->isProfileReactionActive();

	// if complex bookkeeping is on, find all product complexes
	// (this is useful for updating Species Observables and TypeII functions, so keep the info handy).
	// NOTE: this is a brute force approach: check complex of each molecule. there may be a more
	//  elegant way to do this, but it's tricky to get it right.
	if (system->isUsingComplex()) {
		std::unordered_set<Complex*> productComplexSet;
		Complex * complex;
		for ( molIter = products.begin(); molIter != products.end(); molIter++ ) {
			// skip dead molecules
			if ( ! (*molIter)->isAlive() ) continue;
			// get complexID and check if we've already updated that complex
			complex = (*molIter)->getComplex();
			if ( productComplexSet.insert(complex).second )
				productComplexes.push_back(complex);
		}
		if (profileReaction) {
			unsigned long long productComplexMolecules = 0;
			for (std::unordered_set<Complex*>::const_iterator it = productComplexSet.begin();
					it != productComplexSet.end(); ++it) {
				productComplexMolecules +=
						static_cast<unsigned long long>((*it)->getComplexSize());
			}
			system->recordProfileAffectedComplexes(
					static_cast<unsigned long long>(productComplexSet.size()),
					productComplexMolecules);
		}
	}


	// If we're handling observables on the fly, tell each molecule to add itself to observables.
	if (onTheFlyObservables) {
		bool profileObservables = profileReaction;
		ProfileTime profileObservablesStart = profileObservables
			? profileNow() : ProfileTime();
		unsigned long long profileObservableMolecules = profileObservables
			? static_cast<unsigned long long>(products.size()) : 0;

		// molecule observables..
		for ( molIter = products.begin(); molIter != products.end(); molIter++ ) {
			// skip dead molecules
			if ( ! (*molIter)->isAlive() ) continue;
			(*molIter)->addToObservables();
		}

		// species observables..
		if (system->getNumOfSpeciesObs()>0) {
			Complex * c;
			int matches;
			// we can assume that complex bookkeeping is enabled..
			for ( complexIter = productComplexes.begin(); complexIter != productComplexes.end(); ++complexIter ) {
				// update all species observables for this complex
				c = *complexIter;
				matches = 0;
				for ( int i=0; i < system->getNumOfSpeciesObs(); i++ ) {
					matches = system->getSpeciesObs(i)->isObservable(c);
					if (matches > 0) {
						system->getSpeciesObs(i)->add(matches);
					}
				}
			}

			// NOTE: we don't need to handle added population types separately since they are
			//  among the product molecules
		}
		if (profileObservables)
			system->recordProfileObservableAddition(
					profileElapsedSeconds(profileObservablesStart),
					profileObservableMolecules);
	}

	// Now update reaction membership, functions, and update any DOR Groups
	//  also, gather a list of typeII dependencies that will require updating
	typeII_products.clear();
	std::unordered_set<MoleculeType*> typeIIProductSet;
	bool profileMembership = profileReaction;
	ProfileTime profileMembershipStart = profileMembership
		? profileNow() : ProfileTime();
	bool deferMembershipPropensityUpdates =
		directProductsPrepared && this->usesIncrementalMembership() &&
		!useConnectivity;
	if (deferMembershipPropensityUpdates)
		this->system->beginDeferredMembershipPropensityUpdates();
	for ( molIter = products.begin(); molIter != products.end(); molIter++ ) {
		Molecule * mol = *molIter;
		MoleculeType * mt = mol->getMoleculeType();

		// If this moleculeType has typeII dependencies, add it to the list
		// (do this for alive and dead molecules, since molecule deletion may influence
		//    the value of a local function)
		if ( mt->getNumOfTypeIIFunctions() > 0 ) {
			if ( typeIIProductSet.insert(mt).second )
				typeII_products.push_back( mt );
		}

		//Update this molcule's reaction membership
		//  NOTE: as a side-effect, DORreactions that depend on molecule-scoped local functions
		//   (typeI relationship) will be updated as long as UTL is set appropriately.
		if ( mol->isAlive() ) {
			// With -connect, every product molecule is refreshed through the
			// connectivity matrix, including molecules reached only by
			// bonded-neighborhood traversal. Falling back to the full updater
			// whenever such a molecule was present removed the speedup on
			// polymer models, where every firing has them (issue #107).
			bool useConnectedUpdate = useConnectivity;
			bool directProduct = !trackDirectProducts ||
					isDirectProductMolecule(mol, directProductsPrepared);
			if (!directProduct) {
				auto decision = indirectMembershipDecisions.find(mt);
				if (decision != indirectMembershipDecisions.end() &&
						decision->second)
					continue;
			}
			mol->updateRxnMembership(this, useConnectedUpdate, directProduct);
		}
	}
	if (deferMembershipPropensityUpdates)
		this->system->endDeferredMembershipPropensityUpdates();
	// Replenish fixed species inside the firing's deferred-propensity hold so
	// rates that read fixed species or multiple observables are evaluated once
	// from the post-replenishment state (#167).
	this->system->replenishFixedSpeciesInFiring();
	// The products are counted again and are in their reactions: compute what
	// was held, from this state.
	if (this->onTheFlyObservables)
		this->system->endDeferredFiringPropensityUpdates();
	// If this firing split or merged any complexes, refresh rules with
	// pure-context per-complex reactants even if they lie beyond UTL (#116 part 1).
	if (this->system->getComplexTopologyGeneration() != topoGenBefore) {
		this->system->updateComplexCountDependentReactions();
	}
	if (profileMembership)
		system->recordProfileMembershipPhase(
			profileElapsedSeconds(profileMembershipStart));

	// update complex-scoped local functions for typeII dependencies
	// NOTE: as a side-effect, dependent DOR reactions (via typeI molecule dependencies) will be updated

	unsigned long long productComponentMoleculeCount = 0;
	bool productComponentSizesValid = !productComponentSizes.empty();
	for (vector<unsigned int>::iterator componentSize = productComponentSizes.begin();
			componentSize != productComponentSizes.end(); ++componentSize) {
		if (*componentSize == 0)
			productComponentSizesValid = false;
		productComponentMoleculeCount += *componentSize;
	}
	bool canReuseProductComponents =
			!transformationSet->hasTopologyChangingTransform() &&
			!productComponentsTruncated &&
			productComponentSizesValid &&
			productComponentMoleculeCount == products.size();

	// A firing that joins or splits complexes, or adds or removes a molecule,
	// changes what a complex-scoped local function counts in each product
	// complex, though no molecule the function counts need be among the
	// products the traversal limit reached. Refresh every such function on
	// the product complexes, skipping complexes that hold no carrier molecule.
	const unsigned int nTypeIIFromProducts = typeII_products.size();
	if (transformationSet->canChangeComplexMembership()) {
		const vector<MoleculeType *> &complexScoped =
				system->getComplexScopedTypeIIMoleculeTypes();
		for (vector<MoleculeType *>::const_iterator it = complexScoped.begin();
				it != complexScoped.end(); ++it) {
			if (std::find(typeII_products.begin(), typeII_products.end(), *it)
					== typeII_products.end())
				typeII_products.push_back(*it);
		}
	}
	const bool refreshesComplexScoped = typeII_products.size() > nTypeIIFromProducts;

	// No Type-II local function depends on these products: avoid traversing
	// connected components solely to execute an empty update loop.
	if (!typeII_products.empty()) {
		// for each typeII product molecule, update all dependent local functions
		if (system->isUsingComplex()) {
			// this is the easy way: update all typeI molecules on each complex
			if (refreshesComplexScoped) {
				productComplexHoldsCarrier.resize(productComplexes.size());
				unsigned int cIdx = 0;
				for (complexIter = productComplexes.begin(); complexIter != productComplexes.end(); ++complexIter, ++cIdx)
					productComplexHoldsCarrier[cIdx] = system->holdsComplexScopedFunctionCarrier(
							(*complexIter)->complexMembers);
			}
			unsigned int typeIIIdx = 0;
			for ( typeII_iter = typeII_products.begin(); typeII_iter != typeII_products.end(); ++typeII_iter, ++typeIIIdx ) {
				MoleculeType * mt = *typeII_iter;
				const bool addedForMembership = typeIIIdx >= nTypeIIFromProducts;
				for (int i=0; i < mt->getNumOfTypeIIFunctions(); i++) {
					unsigned int cIdx = 0;
					for ( complexIter = productComplexes.begin(); complexIter != productComplexes.end(); ++complexIter, ++cIdx ) {
						if (addedForMembership && !productComplexHoldsCarrier[cIdx])
							continue;
						mt->getTypeIILocalFunction(i)->evaluateOn( *complexIter );
					}
				}
			}
		}
		else {
			if (canReuseProductComponents) {
				// State-only rules leave the product components unchanged. Reuse the
				// component boundaries collected during product preparation.
				list<Molecule*>::iterator componentMolecule = products.begin();
				for (vector<unsigned int>::iterator componentSize = productComponentSizes.begin();
						componentSize != productComponentSizes.end(); ++componentSize) {
					list<Molecule*> connectedMols;
					Molecule *mol = *componentMolecule;
					for (unsigned int i = 0; i < *componentSize; ++i) {
						connectedMols.push_back(*componentMolecule);
						++componentMolecule;
						if (profileReaction)
							system->recordProfileLocalFunctionComponentCandidate(i != 0);
					}

					const bool holdsCarrier = refreshesComplexScoped &&
							system->holdsComplexScopedFunctionCarrier(connectedMols);
					unsigned int typeIIIdx = 0;
					for ( typeII_iter = typeII_products.begin(); typeII_iter != typeII_products.end(); ++typeII_iter, ++typeIIIdx ) {
						MoleculeType * mt = *typeII_iter;
						if (typeIIIdx >= nTypeIIFromProducts && !holdsCarrier)
							continue;
						for (int i=0; i<mt->getNumOfTypeIIFunctions(); i++) {
							LocalFunction * lf = mt->getTypeIILocalFunction(i);
							if ( lf->getEvaluateComplexScope() ) {
								lf->evaluateOn( mol, connectedMols );
							} else {
								// Read with molecule scope only: evaluated on mol
								// alone, the other molecules of the set kept their
								// rates. The branch above gets the same from
								// LocalFunction::evaluateOn(Complex *).
								for ( list<Molecule*>::iterator cm = connectedMols.begin(); cm != connectedMols.end(); ++cm )
									lf->evaluateOn( *cm, LocalFunction::MOLECULE );
							}
						}
					}
				}
			}
			else {
				// this is the hard way: find a representative molecule from each connected set
				//  and evaluate TypeII functions on that representative.
				std::unordered_set<Molecule*> allMols;
				Molecule * mol;
				for ( molIter = products.begin(); molIter != products.end(); molIter++ ) {
					mol = *molIter;
					bool isNewComponent = allMols.insert(mol).second;
					if (profileReaction)
						system->recordProfileLocalFunctionComponentCandidate(!isNewComponent);
					if ( isNewComponent ) {
						// remember everything connected to this molecule so we don't
						// evaluate this connected set multiple times.
						list<Molecule*> connectedMols;
						ProfileConnectivityScope profileConnectivityScope(
							system, PROFILE_CONNECTIVITY_LOCAL_FUNCTION);
						mol->traverseBondedNeighborhood( connectedMols, ReactionClass::NO_LIMIT );
						for ( list<Molecule*>::iterator cm = connectedMols.begin(); cm != connectedMols.end(); ++cm )
							allMols.insert(*cm);

						// evaluate typeII local functions on this connected set
						const bool holdsCarrier = refreshesComplexScoped &&
								system->holdsComplexScopedFunctionCarrier(connectedMols);
						unsigned int typeIIIdx = 0;
						for ( typeII_iter = typeII_products.begin(); typeII_iter != typeII_products.end(); ++typeII_iter, ++typeIIIdx ) {
							MoleculeType * mt = *typeII_iter;
							if (typeIIIdx >= nTypeIIFromProducts && !holdsCarrier)
								continue;
							for (int i=0; i<mt->getNumOfTypeIIFunctions(); i++) {
								LocalFunction * lf = mt->getTypeIILocalFunction(i);
								if ( lf->getEvaluateComplexScope() ) {
									lf->evaluateOn( mol, connectedMols );
								} else {
									// Read with molecule scope only: evaluated on mol
									// alone, the other molecules of the set kept their
									// rates. The branch above gets the same from
									// LocalFunction::evaluateOn(Complex *).
									for ( list<Molecule*>::iterator cm = connectedMols.begin(); cm != connectedMols.end(); ++cm )
										lf->evaluateOn( *cm, LocalFunction::MOLECULE );
								}
							}
						}
					}
				}
			}
		}
	}

	// Initialize species-scope Type-I local functions on newly synthesized
	// molecules whose product complex holds no Type-II molecules of that
	// function (#175).
	if (this->transformationSet->getNumOfAddMoleculeTransforms() > 0) {
		std::unordered_set<LocalFunction*> evaluatedTypeIIFunctions;
		for (typeII_iter = typeII_products.begin(); typeII_iter != typeII_products.end(); ++typeII_iter) {
			MoleculeType *mt = *typeII_iter;
			for (int i = 0; i < mt->getNumOfTypeIIFunctions(); i++)
				evaluatedTypeIIFunctions.insert(mt->getTypeIILocalFunction(i));
		}

		for (unsigned int r = this->transformationSet->getNreactants();
				r < this->transformationSet->getNmappingSets(); ++r) {
			if (mappingSet[r] == 0 || mappingSet[r]->getNumOfMappings() == 0)
				continue;
			Molecule *newMol = mappingSet[r]->get(0)->getMolecule();
			if (newMol == 0 || !newMol->isAlive() || newMol->isPopulationType())
				continue;
			MoleculeType *mt = newMol->getMoleculeType();
			int nTypeI = mt->getNumOfTypeIFunctions();
			if (nTypeI == 0)
				continue;

			if (system->isUsingComplex()) {
				Complex *c = newMol->getComplex();
				for (int i = 0; i < nTypeI; ++i) {
					LocalFunction *lf = mt->getTypeILocalFunction(i);
					if (lf == 0 || !lf->getEvaluateComplexScope())
						continue;
					if (evaluatedTypeIIFunctions.find(lf) != evaluatedTypeIIFunctions.end())
						continue;
					lf->evaluateOn(c);
				}
			} else {
				for (int i = 0; i < nTypeI; ++i) {
					LocalFunction *lf = mt->getTypeILocalFunction(i);
					if (lf == 0 || !lf->getEvaluateComplexScope())
						continue;
					if (evaluatedTypeIIFunctions.find(lf) != evaluatedTypeIIFunctions.end())
						continue;
					lf->evaluateOn(newMol, LocalFunction::SPECIES);
				}
			}
		}
	}

	// A system observable that some local function reads may have moved during
	// this firing. Refresh those cached type-II values once, now that all
	// observable updates for the event are complete (ruleworld/nfsim#104).
	this->system->refreshDirtyGlobalLocalFunctions();

	// update the last reaction firing time
	// this is written to molecule_type_list.tsv at the end of the simulation
	// @author: Arvind R. Subramaniam
	// @date: 13 Nov 2019
	this->system->setLastRxnTime(this->system->getCurrentTime());
	// output to a JSON if the reaction was tagged
	if (this->system->getReactionTrackingStatus()) {
		if (tagged && track) {
			string track_str = "";
			int level = 6; // indentation level
			this->system->current_cpu_time = ((double) (clock() - this->system->start) / (double) CLOCKS_PER_SEC);
			// we need the correct number of commas
			if (this->system->getGlobalEventCounter() != 1) {
				track_str += ",\n";
			} 
			// open firing and write info
			track_str += std::string(level,' ') + "{\n" +
				std::string(level+2,' ') + "\"props\": [";
			if (this->system->getRxnNumberTrack()) {
				track_str += string("\"") + to_string(rxnId) + "\",";
			} else {
				track_str += string("\"") + name + "\",";
			}
			track_str += to_string(this->system->getGlobalEventCounter()) +
					"," + to_string(this->system->getCurrentTime()) + "],\n";

			// write transformation log
			track_str += logstr;
					
			// close firing 
			track_str += std::string(level,' ') + "}";
			//Tidy up
			products.clear();
			productComplexes.clear();
			return track_str;
		}
	}
	//Tidy up
	products.clear();
	productComplexes.clear();
	// AS2023 - returning empty, if we are here logging was off
	return "";
}

void ReactionClass::identifyConnectedReactions() {
	ReactionClass * rxn;
	vector <ReactionClass *> allReactions;
	allReactions = system->getAllReactions();
	for (unsigned int r=0, n=allReactions.size(); r<n; r++) {
		rxn = allReactions.at(r);
		if (this->isReactionConnected(rxn)) this->appendConnectedRxn(rxn);
	}
}

bool ReactionClass::areMoleculeTypeAndComponentPresent(MoleculeType * mt, int cIndex) {
	TemplateMolecule * t2;
	for (unsigned int i=0, n=allReactantTemplates.size(); i<n; i++) {
		t2 = allReactantTemplates[i];
		if (t2->isMoleculeTypeAndComponentPresent(mt, cIndex)) return true;
	}

	return false;
}

bool ReactionClass::isTemplateCompatible(TemplateMolecule * t) {
	TemplateMolecule * t2;
	for (unsigned int i=0, n=allReactantTemplates.size(); i<n; i++) {
		t2 = allReactantTemplates[i];
		if (t->isTemplateCompatible(t2)) return true;
	}

	return false;
}

bool ReactionClass::isTemplateCompatibleWithSharedComponent(TemplateMolecule * t) {
	// Reactions with observable-dependent rate laws (functional, DOR and
	// energy reactions) can change propensity whenever a compatible firing
	// alters the observables their rates read, even without a shared
	// specified component, so keep the broad compatibility fallback for them.
	// Basic (mass-action, MM, saturation, Hill) propensities only depend on
	// their own reactant lists, which a firing can only change through a
	// shared specified component.
	bool broadRateLaw = (reactionType != BASIC_RXN);
	TemplateMolecule * t2;
	for (unsigned int i=0; i<allReactantTemplates.size(); i++) {
		t2 = allReactantTemplates[i];
		if (!t->isTemplateCompatible(t2)) continue;
		if (broadRateLaw || t->sharesSpecifiedComponentWith(t2)) return true;
	}

	return false;
}
