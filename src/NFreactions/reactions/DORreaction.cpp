


#include "reaction.hh"
#include <stdexcept>
#include <sstream>
#include <iomanip>



using namespace std;
using namespace NFcore;


static string negativeRateFactorRefusal(double value, const string &rule,
		CompositeFunction *cf, System *system)
{
	std::ostringstream msg;
	msg << std::setprecision(17) << "ReactionRule " << rule << " has rate law "
	    << (cf != 0 ? cf->getName() : string("?")) << " = " << value
	    << " on one of its reactants";
	if (system != 0) msg << " at time " << system->getCurrentTime();
	msg << ", and a rate cannot be negative.";
	return msg.str();
}

static string negativeRateFactorIn(ReactantTree *tree, double baseRate,
		const string &rule, CompositeFunction *cf, System *system)
{
	for (int i = 0; i < tree->size(); i++) {
		double value = tree->getRateFactor(i);
		if (value * baseRate < 0)
			return negativeRateFactorRefusal(value, rule, cf, system);
	}
	return "";
}

void DORRxnClass::notePendingNegativeRateFactor()
{
	if (!negativeRateFactorPending && system != 0)
		system->notePendingNegativeRateFactor(this);
	negativeRateFactorPending = true;
}

string DORRxnClass::takePendingNegativeRateFactors()
{
	if (!negativeRateFactorPending) return "";
	negativeRateFactorPending = false;
	return negativeRateFactorIn(reactantTree, baseRate, name, cf, system);
}

void DOR2RxnClass::notePendingNegativeRateFactor()
{
	if (!negativeRateFactorPending && system != 0)
		system->notePendingNegativeRateFactor(this);
	negativeRateFactorPending = true;
}

string DOR2RxnClass::takePendingNegativeRateFactors()
{
	if (!negativeRateFactorPending) return "";
	negativeRateFactorPending = false;
	string why = negativeRateFactorIn(reactantTree1, baseRate, name, cf1, system);
	return why.empty() ? negativeRateFactorIn(reactantTree2, baseRate, name, cf2, system) : why;
}


// The mapping a local function of species scope is read at: the head's.  The
// function's value is kept on the molecules of the head template's type (see
// the calls to addTypeIMoleculeDependency() below).  When it changes, each of
// them is given the new value and then re-evaluates the matches it heads
// (Molecule::updateDORRxnValues), so the head's copy is current when its
// matches are re-evaluated and another molecule's copy may not be.  Since #171
// the head is a template the rule changes, and one the rule only tags is
// passed over (#165), so the tag can be on another molecule than the head.
// Read at the tag, the function threw a LocalFunctionException at every
// evaluation when the tagged molecule was of another type, which DORRxnClass
// caught and DOR2RxnClass did not, and gave a stale rate when it was not
// (#173).  Every map generator of the head maps the head molecule, which is in
// the species the tag names.
static int speciesScopeMapping(TemplateMolecule *head, int tagMapping)
{
	if(head->getN_mapGenerators()==0) return tagMapping;
	return (int)head->getMapGenerator(0)->getMappingIndex();
}

namespace {

/* Species are loaded before reaction rules, so compact EnergyPattern rules
 * can size their ordinary partner lists from the current molecule pool.  A
 * later synthesis or an unusual multi-mapping rule still expands normally. */
unsigned int compactReactantListInitialCapacity(
		TransformationSet *transformationSet, int dorReactantIndex)
{
	unsigned int capacity = 1;
	for (unsigned int r = 0; r < transformationSet->getNreactants(); ++r) {
		if ((int)r == dorReactantIndex) continue;
		int moleculeCount = transformationSet->getTemplateMolecule(r)
				->getMoleculeType()->getMoleculeCount();
		if (moleculeCount > (int)capacity)
			capacity = (unsigned int)moleculeCount;
	}
	return capacity;
}

}


//should also accept list of local functions and list of PointerNames for each of the functions...
DORRxnClass::DORRxnClass(
		string name,
		double baseRate,
		string baseRateName,
		TransformationSet *transformationSet,
		CompositeFunction *function,
		vector <string> &lfArgumentPointerNameList, System *s) :
	ReactionClass(name,baseRate,baseRateName,transformationSet,s)
{
	// bngsim: the rule keeps a rate for each molecule and takes it again only
	// when a local function the rate law reads is evaluated on that molecule.
	// Since v2.0.2 a rate law can take the molecule as the argument of a
	// function it calls and read no local function at all (hh(x) with
	// hh(x) = k*2*g()), and then no count or parameter change ever reached
	// the rate: AB at t = 10 was 49.8 where the network gives 55.5.  Checked
	// before anything is allocated, as a throw here runs no destructor.
	if(!function->readsLocalFunction()) {
		throw std::runtime_error("DORRxnClass " + name + ": the rate law takes the tagged molecule as an argument but reads no local function, so its rate on a molecule would never be updated");
	}

	vector <TemplateMolecule *> dorMolecules;

	//////////////////////////////////////////////////////////////////////////////////////////
	//Step 1: Find the DOR reactant, and make sure there is only one.  DOR reactants
	//can be found because they have a LocalFunctionPointer Transformation that keeps
	//information about the pointer onto either a reactant species or a particular molecule
	//in the pattern.
	this->DORreactantIndex = -1;
	for(int r=0; (unsigned)r<n_reactants; r++) {
		for(int i=0; i<transformationSet->getNumOfTransformations(r); i++) {
			Transformation *transform = transformationSet->getTransformation(r,i);
			if((unsigned)transform->getType()==TransformationFactory::LOCAL_FUNCTION_REFERENCE) {

				if(DORreactantIndex==-1)
				{
					if ( transformationSet->getTemplateMolecule(r)->getMoleculeType()->isPopulationType() )
					{   // DOR reactant is a population!
						cout<<"Error when creating DORRxnClass: "<<name<<endl;
						cout<<"DOR reactant cannot be a population type."<<endl;
						exit(1);
					}

					DORreactantIndex=r;
				}
				else if(DORreactantIndex!=r) {
					cout<<"Error when creating DORRxnClass: "<<name<<endl;
					cout<<"DOR reactions currently only support one DOR reactant.  This means that you can"<<endl;
					cout<<"only have a pointer to one or the other of the two reactants, but not both."<<endl;
					exit(1);
				}
			}
		}
	}
	if(DORreactantIndex==-1) {
		cout<<"Error when creating DORRxnClass: "<<name<<endl;
		cout<<"You don't have any pointers onto the Molecules or Species, so you can't have a local function!"<<endl;
		cout<<"That means that this is not a DOR reaction at all!"<<endl;
		exit(1);
	}


	//////////////////////////////////////////////////////////////////////////////////////////
	//Step 2: Some bookkeeping so that we can quickly get the function values from a mapping set
	// Now that we have found the DOR reactant, which can potentially have multiple functions, lets
	// figure out which functions apply to which
	//Array to double check that we have used all pointer references we have created
	bool *hasMatched = new bool [transformationSet->getNumOfTransformations(DORreactantIndex)];
	for(int i=0; i<transformationSet->getNumOfTransformations(DORreactantIndex); i++) hasMatched[i]=false;

	//make sure that we have the right number of functions and argument names
	if((unsigned)function->getNumOfArgs()!=lfArgumentPointerNameList.size()) {
		cout<<"Error when creating DORRxnClass: "<<name<<endl;
		cout<<"Number of arguments and LocalFunctionArgumentPointerNameList size do not match!"<<endl;
		exit(1);
	}


	//
	this->n_argMolecules=lfArgumentPointerNameList.size();
	argIndexIntoMappingSet =  new int [n_argMolecules];
	argMappedMolecule = new Molecule *[n_argMolecules];
	argScope = new int [n_argMolecules];


	for(int i=0; i<(int)lfArgumentPointerNameList.size(); i++) {

		//Now search for the function argument...
		bool match = false;
		for(int k=0; k<transformationSet->getNumOfTransformations(DORreactantIndex); k++) {
			Transformation *transform = transformationSet->getTransformation(DORreactantIndex,k);
			if((unsigned)transform->getType()==TransformationFactory::LOCAL_FUNCTION_REFERENCE) {
				LocalFunctionReference *lfr = static_cast<LocalFunctionReference*>(transform);
				if(lfr->getPointerName()==lfArgumentPointerNameList.at(i)) {
					//If we got here, we found a match, so remember the index of the transformation
					//so we can quickly get the value of the function for any mapping object we try
					//to push on the reactant Tree.

					argIndexIntoMappingSet[i] =  k;
					argMappedMolecule[i] = 0;
					argScope[i] = lfr->getFunctionScope();
					if(argScope[i]==LocalFunction::SPECIES) {
						argIndexIntoMappingSet[i] = speciesScopeMapping(reactantTemplates[DORreactantIndex],k);
					}

					hasMatched[k]=true;
					match=true;
				}
			}
		}
		if(!match){  //If there was no match found, then we've got issues...
			cout<<"Error when creating DOR reaction: "<<name<<endl;
			cout<<"Could not find a match in the templateMolecules for the pointer reference to species/molecule: ";
			cout<<lfArgumentPointerNameList.at(i)<<endl;
			exit(1);
		}
	}

	//Just send out a warning if we didn't use one of the pointer references we were given
	for(int k=0; k<transformationSet->getNumOfTransformations(DORreactantIndex); k++) {
		Transformation *transform = transformationSet->getTransformation(DORreactantIndex,k);
		if((unsigned)transform->getType()==TransformationFactory::LOCAL_FUNCTION_REFERENCE) {
			if(!hasMatched[k]) {
				cout<<endl<<"Warning!  when creating DORrxnClass: "<<name<<endl;
				cout<<"Pointer reference: "<<  static_cast<LocalFunctionReference*>(transform)->getPointerName();
				cout<<" that was provided is not used in the local function definition."<<endl;
	}	}	}


	delete [] hasMatched;

	//////////////////////////////////////////////////////////////////////////////////////////
	///  Step 3: Wheh! now we can finally get on the business of creating the reactant lists
	///  and the reactant tree and setting the usual reactionClass parameters

	//Remember that we are a DOR ReactionClass
	this->reactionType = ReactionClass::DOR_RXN;

	//Set up the reactant tree
	//reactantTree = new ReactantTree(this->DORreactantIndex,transformationSet,4);
	reactantTree = new ReactantTree(this->DORreactantIndex,transformationSet,32,this->system);

	//Set up the reactantLists
	reactantLists = new ReactantList *[n_reactants];
	for(unsigned int r=0; r<n_reactants; r++) {
		if((signed)r!=this->DORreactantIndex)
			reactantLists[r]=(new ReactantList(r,transformationSet,25,this->system));
		else
			reactantLists[r]=0;
	}

	//Initialize a to zero
	this->a=0;


	//Set the actual function
	this->cf = function;

	//Add type I molecule dependencies, so that when this function
	//is reevaluated on a molecule, the molecule knows to update this reaction.
	//This is only necessary for the DOR reactant.
	cf->addTypeIMoleculeDependency( reactantTemplates[DORreactantIndex]->getMoleculeType(), argScope );

}

DORRxnClass::DORRxnClass(
		string name,
		double baseRate,
		string baseRateName,
		TransformationSet *transformationSet,
		int dorReactantIndex,
		System *s,
		unsigned int reactantListInitialCapacity,
		unsigned int reactantTreeInitialCapacity,
		bool allocateReactantLists) :
	ReactionClass(name,baseRate,baseRateName,transformationSet,s),
	cf(0),
	DORreactantIndex(dorReactantIndex),
	n_argMolecules(0),
	argIndexIntoMappingSet(0),
	argMappedMolecule(0),
	argScope(0)
{
	/* This constructor is deliberately limited to the same single weighted
	 * reactant model used by ordinary DOR reactions.  EnergyRxnClass uses it
	 * only for two-reactant binding rules (and one-reactant reverse rules). */
	if (dorReactantIndex < 0 || dorReactantIndex >= (int)n_reactants) {
		cerr << "Invalid weighted reactant index when creating DOR reaction: "
		     << name << endl;
		exit(1);
	}
	if (transformationSet->getTemplateMolecule((unsigned)dorReactantIndex)
			->getMoleculeType()->isPopulationType()) {
		cerr << "A weighted DOR reactant cannot be a population type: "
		     << name << endl;
		exit(1);
	}

	this->reactionType = ReactionClass::DOR_RXN;
	this->reactantTree = new ReactantTree(this->DORreactantIndex,
			transformationSet,reactantTreeInitialCapacity);
	this->reactantLists = new ReactantList *[n_reactants];
	for (unsigned int r=0; r<n_reactants; r++) {
		if ((int)r != this->DORreactantIndex) {
			if (allocateReactantLists)
				this->reactantLists[r] = new ReactantList(
						r, transformationSet, reactantListInitialCapacity);
			else
				this->reactantLists[r] = 0;
		} else {
			this->reactantLists[r] = 0;
		}
	}
	this->a = 0;
}

DORRxnClass::~DORRxnClass() {

	for(unsigned int r=0; r<n_reactants; r++) {
		if(this->DORreactantIndex!=r)
			delete reactantLists[r];
	}

	delete [] reactantLists;
	delete reactantTree;

	delete [] argIndexIntoMappingSet;
	delete [] argMappedMolecule;
	delete [] argScope;

}

void DORRxnClass::init() {

	//Here we have to tell the molecules that they are part of this function
	//and for single molecule functions, we have to tell them also that they are in
	//this function, so they need to update thier value should they be transformed
	for(unsigned int r=0; r<n_reactants; r++)
	{
		reactantTemplates[r]->getMoleculeType()->addReactionClass(this,r);
	}
}



void DORRxnClass::remove(Molecule *m, unsigned int reactantPos)
{
	if(reactantPos==(unsigned)this->DORreactantIndex) {

		// handle the DOR reactant; m can hold more than one match
		int rxnIndex = m->getMoleculeType()->getRxnIndex(this,reactantPos);
		removeAllMatches(m,rxnIndex,reactantTree);
	} else {

		// handle it normally...
		ReactantList *rl = reactantLists[reactantPos];
		int rxnIndex = m->getMoleculeType()->getRxnIndex(this,reactantPos);
		removeAllMatches(m,rxnIndex,rl);
	}
}

bool DORRxnClass::tryToAdd(Molecule *m, unsigned int reactantPos) {
	if (system != 0 && system->isProfilingEnabled())
		system->recordProfileMatchCandidate();

	// see BasicRxnClass::tryToAdd() (#156: note pure-context reactants in
	// reactantLists as well as the DOR reactantTree)
	if (contextCountsPerComplex[reactantPos]) {
		int cSize = m->getComplex()->getComplexSize();
		if (reactantPos == (unsigned)DORreactantIndex) {
			reactantTree->noteMappedComplexSize(cSize);
		} else {
			reactantLists[reactantPos]->noteMappedComplexSize(cSize);
		}
	}
	if (system != 0 && system->isProfilingEnabled())
		system->recordProfileMatchCandidate();
	if(reactantPos==(unsigned)this->DORreactantIndex) {

		// handle the DOR reactant
		int rxnIndex = m->getMoleculeType()->getRxnIndex(this,reactantPos);


		if(reactantTree->getHasClonedMappings()) {
			removeAllMatches(m,rxnIndex,reactantTree);
		}
		//The matches m held go, and each match found now goes in with its rate
		//factor evaluated afresh, a match m already held included: a tag on a
		//molecule other than m may read a value that has changed since
		uint64_t savedTreeMutationGen = reactantTree->getMutationGen();
		MappingIdSet deleteMs = m->getRxnListMappingSet(rxnIndex);
		comparisonResult = reactantTemplates[reactantPos]->compareAll(m,reactantTree,symmetricMappingSet);
		// If the single match is unchanged, drop the unconfirmed tail push and
		// refresh the rate factor in place so reactantTree slot order stays
		// identical between full update and -connect (#116 part 4).
		if (symmetricMappingSet.size() == 1 && deleteMs.size() == 1) {
			unsigned int oldId = *deleteMs.begin();
			MappingSet *oldMs = reactantTree->getMappingSet(oldId);
			MappingSet *newMs = symmetricMappingSet[0];
			if (oldMs != 0 && MappingSet::checkForEquality(oldMs, newMs)) {
				// Refresh TAG/CONTEXT molecule pointers from the new match before
				// discarding it (MappingSet::checkForEquality excludes those).
				for (unsigned int i = 0; i < oldMs->getNumOfMappings(); ++i) {
					oldMs->set(i, newMs->get(i)->getMolecule());
				}
				reactantTree->removeMappingSet(newMs->getId());
				reactantTree->restoreMutationGen(savedTreeMutationGen);
				double localFunctionValue = this->evaluateLocalFunctions(oldMs);
				reactantTree->updateValue(oldId, localFunctionValue);
				return true;
			}
		}
		for(vector<MappingSet *>::iterator it=symmetricMappingSet.begin();it!=symmetricMappingSet.end();++it){
			double localFunctionValue = this->evaluateLocalFunctions(*it);
			reactantTree->confirmPush((*it)->getId(),localFunctionValue);
			m->setRxnListMappingId(rxnIndex,(*it)->getId());
		}
		for(MappingIdSet::iterator it=deleteMs.begin();it!=deleteMs.end(); ++it){
			m->deleteRxnListMappingId(rxnIndex,*it);
			reactantTree->removeMappingSet(*it);
		}
	} else {

		//Get the specified reactantList
		ReactantList *rl = reactantLists[reactantPos];
		int rxnIndex = m->getMoleculeType()->getRxnIndex(this,reactantPos);

		if(rl->getHasClonedMappings()) {
			removeAllMatches(m,rxnIndex,rl);
		}

		//Here we get the standard update...
		if(reactantMayFork[reactantPos]) {
			//m can hold more than one match (see BasicRxnClass::tryToAdd())
			updateListMatches(m,reactantPos,rl,rxnIndex);
		}
		else if(m->getRxnListMappingId(rxnIndex)>=0) //If we are in this reaction...
		{
			if(!reactantTemplates[reactantPos]->compare(m)) {
				rl->removeMappingSet(m->getRxnListMappingId(rxnIndex));
				m->setRxnListMappingId(rxnIndex,Molecule::NOT_IN_RXN);
			}

		} else {
			//Try to map it!
			MappingSet *ms = rl->pushNextAvailableMappingSet();
			comparisonResult = reactantTemplates[reactantPos]->compare(m,rl,ms);
			//if(!reactantTemplates[reactantPos]->compare(m,rl,ms)) {
			if(!comparisonResult){
				//we must remove, if we did not match.  This will also remove
				//everything that was cloned off of the mapping set
				rl->removeMappingSet(ms->getId());
			} else {
				m->setRxnListMappingId(rxnIndex,ms->getId());
			}
		}




	}
	return true;
}


int DORRxnClass::getReactantCount(unsigned int reactantIndex) const
{
	if(reactantIndex==(unsigned)this->DORreactantIndex) {
		return reactantTree->size();
	}
	return isPopulationType[reactantIndex] ?
		       reactantLists[reactantIndex]->getPopulation()
	         : reactantLists[reactantIndex]->size();
}


int DORRxnClass::getCorrectedReactantCount(unsigned int reactantIndex) const
{
	if(reactantIndex==(unsigned)this->DORreactantIndex) {
		return contextCountsPerComplex[reactantIndex]
		         ? countDistinctComplexes(reactantTree, system)
		         : reactantTree->size();
	}

	// contextCountsPerComplex counts a reactant the rule never transforms once
	// per complex, which is how BNG counts one.  A MatchOnce reactant is counted
	// once per match like any other, and fire() thins a pick of it back to once
	// per complex.  (This count never collapsed it: a list notes that its matches
	// may share a complex only for a context reactant.)
	if (contextCountsPerComplex[reactantIndex] && !isPopulationType[reactantIndex]) {
		return countDistinctComplexes(reactantLists[reactantIndex], system);
	}

	return isPopulationType[reactantIndex] ?
			   std::max( reactantLists[reactantIndex]->getPopulation()
			             - identicalPopCountCorrection[reactantIndex], 0 )
			 : reactantLists[reactantIndex]->size();
}

/*
JJT: this function is called if the default mappingset information is sending the wrong parameter to the local function when using a species
scope label. for now the solution is to try every molecule referenced by the mapping set. This may be inefficient but it will only be as long
as the length of a pattern defined by the user (usually 5-6 mt long) multiplied by the lenght of the observable referenced by the local function,
so O(nm) with n, m <~ 6.
*/
double DORRxnClass::pickLocalFunctionParameter(MappingSet* ms, int index, MoleculeType ** type1_Mol, int n_type1_Mol, int* reactantCounts)
{
		for(unsigned int r=0; r<ms->getNumOfMappings(); r++)
		{
			for(int type1_i=0; type1_i<n_type1_Mol; type1_i++){
				auto it = type1_Mol[type1_i];
				if(it == ms->get(r)->getMolecule()->getMoleculeType()){
					try{
						this->argMappedMolecule[index] = ms->get(r)->getMolecule();
						return this->cf->evaluateOn(this->argMappedMolecule,this->argScope, reactantCounts, this->n_reactants);
						
					}
					catch(LocalFunctionException &lfe){
						if(lfe.getIndex() == index){
							continue;
						}
						else{
							return this->pickLocalFunctionParameter(ms, lfe.getIndex(), lfe.getType1_Mol(), lfe.get_n_type1_Mol(), reactantCounts);
						}
						
					}
				}
			}
		}
		// there is truly no possible mapping. User mistake prob, the error message could use somem improvement
		cout<<"Internal error in LocalFunction::evaluateOn()! Trying to evaluate a function with unknown scope."<<endl;
		exit(1);

}
//This function takes a given mappingset and looks up the value of its local
//functions based on the local functions that were defined
double DORRxnClass::evaluateLocalFunctions(MappingSet *ms)
{
	//Go through each function, and set the value of the function
	//this->argMappedMolecule

	//Grab the molecules needed for the local function to evaluate
	//default initialization


	for(int i=0; i<this->n_argMolecules; i++) {
		this->argMappedMolecule[i] = ms->get(this->argIndexIntoMappingSet[i])->getMolecule();
	}

	int * reactantCounts = new int[this->n_reactants];
	for(unsigned int r=0; r<n_reactants; r++) {
		if(r==this->DORreactantIndex) {
			reactantCounts[r]= reactantTree->size();
		}
		else {
			reactantCounts[r]=reactantLists[r]->size();
		}
	}
	double value;
	try{
		value = this->cf->evaluateOn(argMappedMolecule,argScope, reactantCounts, n_reactants);
	}
	catch(LocalFunctionException &lfe){
		//the parameter sent in argMappedMolecule cannot be mapped to an observable in the local function
		//solution here: just try everything taht we reference in ms for the parameter in question
		value = this->pickLocalFunctionParameter(ms, lfe.getIndex(), lfe.getType1_Mol(), lfe.get_n_type1_Mol(), reactantCounts);
	}
	endloop:
	delete [] reactantCounts;

	if (value * baseRate < 0) notePendingNegativeRateFactor();
	return value;


}


double DORRxnClass::update_a() {
	if (useRuleMonkey) {
		a = exactRuleMonkey_a();
		return a;
	}
	a = baseRate;
	for(unsigned int i=0; i<n_reactants; i++) {
		if(i!=DORreactantIndex) {
			a*=(double)getCorrectedReactantCount(i);
		} else {
			// This reactant's propensity comes from the tree's rate factor sum, not
			// from a count, so per-complex counting has to be applied to the sum.
			a *= contextCountsPerComplex[i]
			       ? perComplexRateFactorSum(reactantTree)
			       : reactantTree->getRateFactorSum();
		}
	}
	return a;
}

double DORRxnClass::exactRuleMonkey_a()
{
	// Match RuleMonkey 3.x (FunctionProduct / DOR1 path):
	// Propensity is the product of the DOR rate-factor sum and the other
	// reactants' counts, scaled by baseRate (which carries symmetry_factor).
	// Same-molecule and same-complex pairs are rejected at fire time as null
	// events by TransformationSet::checkMolecularity(), avoiding O(N*M) scans
	// and stale propensities after distant complex splits.
	if (this->totalRateFlag) {
		double exact_a = baseRate;
		for (unsigned int i = 0; i < n_reactants; i++) {
			if (getCorrectedReactantCount(i) == 0) exact_a = 0.0;
		}
		return exact_a;
	}

	double exact_a = baseRate;
	for (unsigned int i = 0; i < n_reactants; i++) {
		if ((int)i != DORreactantIndex) {
			exact_a *= (double)getCorrectedReactantCount(i);
		} else {
			exact_a *= contextCountsPerComplex[i]
			             ? perComplexRateFactorSum(reactantTree)
			             : reactantTree->getRateFactorSum();
		}
	}
	return exact_a;
}

void DORRxnClass::pickRuleMonkeyMappingSets(double random_A_number) const
{
	// Match RuleMonkey 3.x (select_reactants is_function_product path):
	// draw each non-DOR reactant independently (uniformly per complex when
	// pure-context) and draw the DOR reactant weighted by its tree factors.
	for (unsigned int i = 0; i < n_reactants; i++) {
		if ((int)i != DORreactantIndex) {
			if (isPopulationType[i]) {
				reactantLists[i]->pickRandomFromPopulation(mappingSet[i], system->getRNG());
			} else if (contextCountsPerComplex[i] && reactantLists[i]->mayShareComplexes()) {
				static thread_local std::vector<MappingSet*> reps;
				collectReactantRepresentatives(reactantLists[i], true, reps);
				if (!reps.empty()) {
					int idx = system->getRNG().random_int(0, (int)reps.size());
					mappingSet[i] = reps[idx];
				} else {
					reactantLists[i]->pickRandom(mappingSet[i], system->getRNG());
				}
			} else {
				reactantLists[i]->pickRandom(mappingSet[i], system->getRNG());
			}
		}
	}

	if (contextCountsPerComplex[DORreactantIndex] && reactantTree->mayShareComplexes()) {
		std::set<int> seen;
		static thread_local std::vector<MappingSet*> reps;
		static thread_local std::vector<double> weights;
		reps.clear();
		weights.clear();
		double totalW = 0.0;
		int sz = reactantTree->size();
		for (int i = 0; i < sz; ++i) {
			MappingSet *ms = reactantTree->getMappingSetByIndex(i);
			if (!ms || ms->getNumOfMappings() == 0) continue;
			Mapping *m = ms->get(0);
			if (!m || !m->getMolecule()) continue;
			if (seen.insert(m->getMolecule()->getComplexID()).second) {
				double w = reactantTree->getRateFactor(i);
				reps.push_back(ms);
				weights.push_back(w);
				totalW += w;
			}
		}
		if (!reps.empty() && totalW > 0.0) {
			double r = system->getRNG().random(totalW);
			double cum = 0.0;
			size_t chosen = reps.size() - 1;
			for (size_t k = 0; k < reps.size(); ++k) {
				cum += weights[k];
				if (r <= cum) { chosen = k; break; }
			}
			mappingSet[DORreactantIndex] = reps[chosen];
			return;
		}
	}

	double treeSum = reactantTree->getRateFactorSum();
	double drawVal = system->getRNG().random(treeSum);
	reactantTree->pickReactantFromValue(mappingSet[DORreactantIndex], drawVal, 1.0);
}


void DORRxnClass::pickMappingSets(double randNumber) const
{
	if (useRuleMonkey) {
		pickRuleMonkeyMappingSets(randNumber);
		return;
	}
	//here we cannot just select a random molecule.  This is where all of our hard
	//(as well as all the other reactants.  So here we go...
	double rateFactorMultiplier = baseRate;
	for(unsigned int i=0; i<n_reactants; i++) {
		if(i!=(unsigned)DORreactantIndex) {
			if ( isPopulationType[i] ) {
				reactantLists[i]->pickRandomFromPopulation(mappingSet[i], system->getRNG());
			} else if (contextCountsPerComplex[i]) {
				// bngsim: once per complex, as getCorrectedReactantCount() counts it
				pickOncePerComplex(reactantLists[i], mappingSet[i], system);
			} else {
				reactantLists[i]->pickRandom(mappingSet[i], system->getRNG());
			}
			// bngsim: the count update_a() multiplies a by.  randNumber is drawn
			// on [0, a), and the tree is searched for the leaf where its running
			// sum of rate factors times this multiplier passes randNumber.  With
			// the uncorrected count, a reactant the rule does not change counted
			// once per complex (RuleWorld/nfsim#156) made the multiplier m times
			// too large where each complex holds m matches, so only the first
			// 1/m of the tree's weight could be drawn: the total rate was right,
			// but the rule fired on the wrong molecules.
			rateFactorMultiplier*=getCorrectedReactantCount(i);
		}
	}

	if(randNumber<0) randNumber = system->getRNG().random(this->a);
	if (contextCountsPerComplex[DORreactantIndex]
			&& countDistinctComplexes(reactantTree, system) < reactantTree->size()) {
		// bngsim: update_a() sums one rate factor per complex for a tagged
		// reactant the rule does not change, so randNumber / the multiplier lies
		// on [0, that sum), and a search of the whole tree, whose sum is larger,
		// could reach only its first part.  Draw on the per-complex terms.
		mappingSet[DORreactantIndex] =
				pickFromTreeOncePerComplex(reactantTree, randNumber / rateFactorMultiplier);
		return;
	}
	reactantTree->pickReactantFromValue(mappingSet[DORreactantIndex],randNumber,rateFactorMultiplier);

	//mappingSet[DORreactantIndex]->printDetails();
	//reactantTree->printDetails();
}

void DORRxnClass::notifyRateFactorChange(Molecule * m, int reactantIndex, int rxnListIndex) {
	if(reactantIndex==DORreactantIndex) {
		double newValue = evaluateLocalFunctions(reactantTree->getMappingSet(rxnListIndex));
		reactantTree->updateValue(rxnListIndex,newValue);
	} else {
		cout<<"Internal Error in DORRxnClass::notifyRateFactorChange!!  : trying to change a rate\n";
		cout<<"factor of a non-DOR reactant.  That means this function was called in error!\n";
		exit(1);
	}
}


void DORRxnClass::printDetails() const
{
	cout<<"DORRxnClass: " << name <<"  ( baseRate="<<baseRate<<",  a="<<a<<", fired="<<fireCounter<<" times )"<<endl;
	for(unsigned int r=0; r<n_reactants; r++)
	{
		if(r!=(unsigned)DORreactantIndex) {
			cout<<"      -|"<< this->getReactantCount(r)<<" mappings|\t";
			cout<<this->reactantTemplates[r]->getPatternString()<<"\n";
		} else {

			cout<<"      -(DOR) |"<< this->getReactantCount(r)<<" mappings|\t";
			cout<<this->reactantTemplates[r]->getPatternString()<<"\n";
			cout<<"             (rateFactorSum="<<reactantTree->getRateFactorSum();
			cout<<")."<<endl;
		    //reactantTree->printDetails();
		}
	}

	//this->printFullDetails();

	if(n_reactants==0)
		cout<<"      >No Reactants: so this rule either creates new species or does nothing."<<endl;
}







EnergyRxnClass::EnergyRxnClass(
		string name,
		double baseRate,
		string baseRateName,
		TransformationSet *transformationSet,
		int dorReactantIndex,
		const EnergyBindingContext &context,
		double phi,
		double RT,
		bool isForward,
		System *s) :
	/* Compact forward EnergyPattern rules track a single weighted promoter
	 * mapping against an ordinary partner pool.  Size that pool from the
	 * species already loaded by NFinput so common monomer pools do not pay
	 * geometric list growth; reverse rules have no ordinary partner list.  The
	 * weighted tree stays deliberately small and expands for unusual contexts. */
	DORRxnClass(name,baseRate,baseRateName,transformationSet,dorReactantIndex,s,
			compactReactantListInitialCapacity(transformationSet, dorReactantIndex), 1,
			false),
	conditionalTerms(context.conditionalTerms),
	basePatternIndices(context.basePatternIndices),
	requiresPartnerCheck(false),
	componentMaskFastPath(true),
	baseEnergy(context.baseEnergy),
	phi(phi),
	RT(RT),
	isForward(isForward),
	staticEa0(0.0),
	simpleMembership(false),
	compactFactorizedPropensity(false),
	compactForwardPartnerPropensity(false),
	compactReversePropensity(false),
	preFireBindingFastPath(false),
	reactionCenterComponentIndex(-1),
	partnerComponentIndex(-1),
	partnerMoleculeType(0),
	partnerPool(0),
	compactPartnerMappingSet(0),
	weightedDependencyMask(0),
	dependencyMaskValid(true),
	singleConditionalTermFastPath(false),
	baseEnergyRateFactor(0.0),
	conditionedEnergyRateFactor(0.0),
	multiConditionalTermFastPath(false),
	conditionalRateFactors(),
	compactRateFactor(0.0),
	minimumConditionalBits(0),
	directProductListDecisionKnown(false),
	directProductListSafe(false)
{
	/* The compact input path currently supplies contexts on the first
	 * reaction-center molecule.  Its mapping is the first mapping in both the
	 * forward two-reactant rule and the reverse connected rule. */
	if (dorReactantIndex != 0 || context.conditions.empty()) {
		cerr << "Invalid compact energy reaction context for " << name << endl;
		exit(1);
	}

	MoleculeType *weightedType = reactantTemplates[dorReactantIndex]->getMoleculeType();
	if (!context.conditions.empty() &&
			weightedType->getName() != context.conditions.front().molType) {
		cerr << "Compact energy reaction weighted template does not match its "
			 << "context molecule type for " << name << endl;
		exit(1);
	}
	for (const auto &condition : context.conditions) {
		if (condition.reactantIdx != 0) {
			cerr << "Compact energy reaction context is not on reactant 0 for "
			     << name << endl;
			exit(1);
		}
		conditionComponentIndices.push_back(
			weightedType->getCompIndexFromName(condition.compName));
		MoleculeType *expectedPartnerMT = 0;
		int expectedPartnerCompIdx = -1;
		int expectedPartnerEqClass = -1;
		if (!condition.partnerType.empty() && system != 0) {
			expectedPartnerMT = system->getMoleculeTypeByName(condition.partnerType);
			if (expectedPartnerMT != 0 && !condition.partnerComp.empty()) {
				if (expectedPartnerMT->isEquivalentComponent(condition.partnerComp)) {
					expectedPartnerEqClass =
						expectedPartnerMT->getEquivalencyClassNumber(condition.partnerComp);
				} else {
					expectedPartnerCompIdx =
						expectedPartnerMT->getCompIndexFromName(condition.partnerComp);
				}
			}
			if (expectedPartnerMT != 0) requiresPartnerCheck = true;
		}
		conditionPartnerTypes.push_back(expectedPartnerMT);
		conditionPartnerCompIndices.push_back(expectedPartnerCompIdx);
		conditionPartnerEqClasses.push_back(expectedPartnerEqClass);
	}
	for (unsigned int ti=0; ti<conditionalTerms.size(); ti++) {
		std::uint64_t componentMask = 0;
		for (unsigned int ci=0; ci<conditionComponentIndices.size(); ci++) {
			if ((conditionalTerms[ti].conditionMask &
					(std::uint64_t(1) << ci)) == 0)
				continue;
			int componentIndex = conditionComponentIndices[ci];
			if (componentIndex < 0 || componentIndex >= 64) {
				componentMaskFastPath = false;
				break;
			}
			componentMask |=
					(std::uint64_t(1) << componentIndex);
		}
		conditionalComponentMasks.push_back(componentMask);
	}
	if (componentMaskFastPath && !conditionalComponentMasks.empty()) {
		minimumConditionalBits = 64;
		for (unsigned int ti = 0; ti < conditionalComponentMasks.size(); ++ti) {
			std::uint64_t mask = conditionalComponentMasks[ti];
			unsigned int bits = 0;
			while (mask != 0) {
				mask &= (mask - 1);
				++bits;
			}
			if (bits < minimumConditionalBits)
				minimumConditionalBits = bits;
		}
		if (minimumConditionalBits == 64)
			minimumConditionalBits = 0;
	}

	/* Compact input creates only a reaction-center constraint on the weighted
	 * molecule.  Cache its two binding endpoints so membership refreshes can
	 * update the DOR tree directly instead of recursively comparing the
	 * template on every energy reaction.  Leave unusual/symmetric templates on
	 * the general DOR path. */
	if (transformationSet->getNumOfTransformations(0) > 0) {
		Transformation *center = transformationSet->getTransformation(0, 0);
		reactionCenterComponentIndex = center->getComponentIndex();
		if (isForward && n_reactants == 2 &&
				transformationSet->getNumOfTransformations(1) == 1 &&
				center->getType() == TransformationFactory::BINDING) {
			Transformation *partner = transformationSet->getTransformation(1, 0);
			partnerComponentIndex = partner->getComponentIndex();
			partnerMoleculeType = reactantTemplates[1]->getMoleculeType();
			simpleMembership =
				partner->getType() == TransformationFactory::EMPTY &&
				!partnerMoleculeType->isPopulationType() &&
				reactantTemplates[0]->getN_symComps() == 0 &&
				reactantTemplates[0]->getN_connectedTo() == 0 &&
				reactantTemplates[1]->getN_symComps() == 0 &&
				reactantTemplates[1]->getN_connectedTo() == 0;
		} else if (!isForward && n_reactants == 1 &&
				transformationSet->getNumOfTransformations(0) == 2 &&
				center->getType() == TransformationFactory::UNBINDING) {
			Transformation *partner = transformationSet->getTransformation(0, 1);
			partnerComponentIndex = partner->getComponentIndex();
			TemplateMolecule *partnerTemplate = partner->getTemplateMolecule();
			partnerMoleculeType = partnerTemplate->getMoleculeType();
			simpleMembership =
				partner->getType() == TransformationFactory::EMPTY &&
				reactantTemplates[0]->getN_symComps() == 0 &&
				reactantTemplates[0]->getN_connectedTo() == 0 &&
				partnerTemplate->getN_symComps() == 0 &&
				partnerTemplate->getN_connectedTo() == 0;
		}
	}
	preFireBindingFastPath = simpleMembership && isForward &&
		n_reactants == 2 &&
		transformationSet->getNumOfTransformations(0) == 1 &&
		transformationSet->getNumOfTransformations(1) == 1;

	if (simpleMembership && isForward && n_reactants == 2) {
		partnerPool = partnerMoleculeType->getOrCreateCompactPartnerPool(
				partnerComponentIndex);
		compactPartnerMappingSet = transformationSet->generateBlankMappingSet(1, 0);
	}
	compactFactorizedPropensity = simpleMembership &&
			!contextCountsPerComplex[DORreactantIndex] &&
			!matchOncePerReactant[DORreactantIndex];
	compactForwardPartnerPropensity = compactFactorizedPropensity &&
			isForward && n_reactants == 2 && DORreactantIndex == 0 &&
			partnerPool != 0 && !contextCountsPerComplex[1] &&
			!matchOncePerReactant[1];
	compactReversePropensity = compactFactorizedPropensity &&
			!isForward && n_reactants == 1 && DORreactantIndex == 0;
	if (simpleMembership) {
		if (reactionCenterComponentIndex < 0 ||
				reactionCenterComponentIndex >= 64) {
			dependencyMaskValid = false;
		} else {
			weightedDependencyMask |=
					(std::uint64_t(1) << reactionCenterComponentIndex);
		}
		for (unsigned int ci=0; ci<conditionComponentIndices.size(); ci++) {
			int componentIndex = conditionComponentIndices[ci];
			if (componentIndex < 0 || componentIndex >= 64) {
				dependencyMaskValid = false;
			} else {
				weightedDependencyMask |=
						(std::uint64_t(1) << componentIndex);
			}
		}
	} else if (n_reactants > 1 && reactantLists[1] == 0) {
		/* The compact constructor suppresses non-weighted lists until the
		 * template has been classified. Unsupported contexts use the normal DOR
		 * implementation and therefore need the ordinary list. */
		reactantLists[1] = new ReactantList(
				1, transformationSet,
				compactReactantListInitialCapacity(transformationSet,
						dorReactantIndex));
	}
	rebuildFactorCache();
}

void EnergyRxnClass::rebuildFactorCache()
{
	singleConditionalTermFastPath = false;
	multiConditionalTermFastPath = false;
	conditionalRateFactors.clear();
	if (componentMaskFastPath && conditionalTerms.size() == 1) {
		double energyCoefficient = isForward ? phi : (phi - 1.0);
		baseEnergyRateFactor =
			exp(-(energyCoefficient * baseEnergy) / RT);
		conditionedEnergyRateFactor =
			exp(-(energyCoefficient *
				(baseEnergy + conditionalTerms[0].energyValue)) / RT);
		singleConditionalTermFastPath = true;
	} else if (componentMaskFastPath && conditionalTerms.size() > 1 &&
			conditionalTerms.size() <= 8) {
		double energyCoefficient = isForward ? phi : (phi - 1.0);
		unsigned int combinationCount =
				1u << static_cast<unsigned int>(conditionalTerms.size());
		conditionalRateFactors.resize(combinationCount);
		for (unsigned int combination = 0;
				combination < combinationCount; ++combination) {
			double deltaG = baseEnergy;
			for (unsigned int ti = 0; ti < conditionalTerms.size(); ++ti) {
				if (combination & (1u << ti))
					deltaG += conditionalTerms[ti].energyValue;
			}
			conditionalRateFactors[combination] =
				exp(-(energyCoefficient * deltaG) / RT);
		}
		multiConditionalTermFastPath = true;
	}
}

void EnergyRxnClass::setLiveEnergyExpressions(
		std::function<double()> phiExprFn,
		std::function<double()> ea0ExprFn,
		double ea0Val)
{
	phiExpression = std::move(phiExprFn);
	ea0Expression = std::move(ea0ExprFn);
	staticEa0 = ea0Val;
}

void EnergyRxnClass::resetBaseRateFromSystemParamter()
{
	bool changed = false;
	if (phiExpression) {
		const double newPhi = phiExpression();
		if (!std::isfinite(newPhi)) {
			cerr << "Error: Arrhenius reaction '" << name
			     << "' phi parameter is not finite. Quitting." << endl;
			exit(1);
		}
		phi = newPhi;
		changed = true;
	}
	if (ea0Expression) {
		const double newEa0 = ea0Expression();
		if (!std::isfinite(newEa0)) {
			cerr << "Error: Arrhenius reaction '" << name
			     << "' Ea0 parameter is not finite. Quitting." << endl;
			exit(1);
		}
		double updatedBaseRate = std::exp(-newEa0 / RT);
		if (!std::isfinite(updatedBaseRate) || updatedBaseRate < 0.0) {
			cerr << "Error: Arrhenius reaction '" << name
			     << "' activation rate is not finite and non-negative. Quitting." << endl;
			exit(1);
		}
		if (!this->totalRateFlag) {
			if (transformationSet->usingSymmetryFactor()) {
				updatedBaseRate *= transformationSet->getSymmetryFactor();
			} else if (isDimerStyle) {
				updatedBaseRate *= 0.5;
			}
		}
		updatedBaseRate *= reactantVolumeConversionFactor;
		if (reactantVolumeScaling) {
			reactantUnscaledBaseRate = updatedBaseRate / reactantVolumeConversionFactor;
		}
		this->baseRate = updatedBaseRate;
		changed = true;
	}
	EnergyFunction *ef = (system != 0) ? system->getEnergyFunction() : 0;
	if (ef != 0) {
		if (!basePatternIndices.empty()) {
			double newBaseG = 0.0;
			for (int pi : basePatternIndices) {
				if (pi >= 0 && pi < ef->getNumPatterns()) {
					newBaseG += ef->getPattern(pi).energyValue;
				}
			}
			baseEnergy = newBaseG;
			changed = true;
		}
		for (auto &term : conditionalTerms) {
			if (term.sourcePatternIndex >= 0 &&
					term.sourcePatternIndex < ef->getNumPatterns()) {
				term.energyValue = ef->getPattern(term.sourcePatternIndex).energyValue;
				changed = true;
			}
		}
	}
	if (changed) {
		rebuildFactorCache();
		for (int i = 0; i < reactantTree->size(); ++i) {
			MappingSet *ms = reactantTree->getMappingSetByIndex(static_cast<unsigned int>(i));
			if (ms == 0) continue;
			reactantTree->updateValue(ms->getId(), evaluateLocalFunctions(ms));
		}
		if (compactFactorizedPropensity) {
			refreshCompactRateFactor();
		}
		update_a();
	} else {
		ReactionClass::resetBaseRateFromSystemParamter();
	}
}

bool EnergyRxnClass::conditionMatchesMolecule(
		Molecule *weightedMolecule, unsigned int ci) const
{
	const int compIdx = conditionComponentIndices[ci];
	if (!weightedMolecule->isBindingSiteBonded(compIdx)) return false;
	if (ci < conditionPartnerTypes.size() && conditionPartnerTypes[ci] != 0) {
		Molecule *partner = weightedMolecule->getBondedMolecule(compIdx);
		if (partner == 0 || partner->getMoleculeType() != conditionPartnerTypes[ci])
			return false;
		const int bondedSiteIdx =
			weightedMolecule->getBondedMoleculeBindingSiteIndex(compIdx);
		if (ci < conditionPartnerCompIndices.size() &&
				conditionPartnerCompIndices[ci] >= 0 &&
				bondedSiteIdx != conditionPartnerCompIndices[ci])
			return false;
		if (ci < conditionPartnerEqClasses.size() &&
				conditionPartnerEqClasses[ci] >= 0) {
			if (!partner->getMoleculeType()->isEquivalentComponent(bondedSiteIdx) ||
					partner->getMoleculeType()->getEquivalenceClassNumber(bondedSiteIdx) !=
						conditionPartnerEqClasses[ci])
				return false;
		}
	}
	return true;
}

EnergyRxnClass::~EnergyRxnClass()
{
	delete compactPartnerMappingSet;
	compactPartnerMappingSet = 0;
}

void EnergyRxnClass::refreshCompactRateFactor()
{
	if (compactFactorizedPropensity)
		compactRateFactor = reactantTree->getRateFactorSum();
}

double EnergyRxnClass::update_a()
{
	/* The compact representation has a factored propensity: the weighted
	 * molecule tree contributes the sum of its energy factors and a forward
	 * binding rule contributes the size of its shared partner pool.  Keep the
	 * generic DOR implementation for non-compact rules and for the less common
	 * counting modes that require complex deduplication. */
	if (compactFactorizedPropensity) {
		if (compactForwardPartnerPropensity) {
			a = baseRate * compactRateFactor *
					static_cast<double>(partnerPool->size());
			return a;
		}
		if (compactReversePropensity) {
			a = baseRate * compactRateFactor;
			return a;
		}
	}
	return DORRxnClass::update_a();
}

double EnergyRxnClass::getCompactPartnerPoolCoefficient() const
{
	if (compactForwardPartnerPropensity)
		return baseRate * compactRateFactor;
	return 0.0;
}

double EnergyRxnClass::update_a_for_compact_partner_pool(int poolSize)
{
	if (compactForwardPartnerPropensity) {
		a = baseRate * compactRateFactor * static_cast<double>(poolSize);
		return a;
	}
	return update_a();
}

bool EnergyRxnClass::tryToAdd(Molecule *m, unsigned int reactantPos)
{
	if (!simpleMembership)
		return DORRxnClass::tryToAdd(m, reactantPos);
	tryToAddCompact(m, reactantPos);
	return true;
}

bool EnergyRxnClass::tryToAddAndReportChange(
		Molecule *m, unsigned int reactantPos)
{
	if (!simpleMembership) {
		tryToAdd(m, reactantPos);
		return true;
	}
	return tryToAddCompact(m, reactantPos);
}

bool EnergyRxnClass::tryToAddWithIndex(
		Molecule *m, unsigned int reactantPos, int rxnIndex)
{
	if (!simpleMembership)
		return DORRxnClass::tryToAdd(m, reactantPos);
	return tryToAddCompact(m, reactantPos, rxnIndex);
}

bool EnergyRxnClass::tryToAddAndReportChangeWithIndex(
		Molecule *m, unsigned int reactantPos, int rxnIndex)
{
	if (!simpleMembership) {
		tryToAdd(m, reactantPos);
		return true;
	}
	return tryToAddCompact(m, reactantPos, rxnIndex);
}

bool EnergyRxnClass::tryToAddCompact(
		Molecule *m, unsigned int reactantPos, int rxnIndex)
{

	if (system != 0 && system->isProfilingEnabled())
		system->recordProfileMatchCandidate();

	/* The unweighted ligand side of a compact forward rule has exactly one
	 * empty-site constraint.  All simple rules for the same endpoint share this
	 * pool, so only the first membership change needs to mutate storage. */
	if (isForward && reactantPos == 1) {
		bool matches = m->isBindingSiteOpen(partnerComponentIndex);
		partnerPool->refresh(m,
				static_cast<unsigned int>(m->getMolListId()), matches);
		/* The pool is shared by all simple rules for this endpoint.  Even when
		 * this rule's call is idempotent, its propensity still depends on the
		 * shared pool count and must be included in a deferred update. */
		return true;
	}

	if (reactantPos != (unsigned int)DORreactantIndex) {
		DORRxnClass::tryToAdd(m, reactantPos);
		return true;
	}

	if (rxnIndex < 0)
		rxnIndex = m->getMoleculeType()->getRxnIndex(this, reactantPos);
	Molecule *partnerMolecule = 0;
	bool matches = false;
	if (isForward) {
		matches = m->isBindingSiteOpen(reactionCenterComponentIndex);
	} else if (m->isBindingSiteBonded(reactionCenterComponentIndex)) {
		partnerMolecule = m->getBondedMolecule(reactionCenterComponentIndex);
		matches = partnerMolecule != 0 &&
				partnerMolecule->getMoleculeType() == partnerMoleculeType &&
				m->getBondedMoleculeBindingSiteIndex(reactionCenterComponentIndex) ==
					partnerComponentIndex;
	}
	if (!matches) {
		bool changed = m->getRxnListMappingId(rxnIndex) >= 0;
		while (m->getRxnListMappingId(rxnIndex) >= 0) {
			int mappingId = m->getRxnListMappingId(rxnIndex);
			m->deleteRxnListMappingId(rxnIndex, mappingId);
			reactantTree->removeMappingSet(mappingId);
		}
		if (changed)
			refreshCompactRateFactor();
		return changed;
	}

	const MappingIdSet& existingMappings = m->getRxnListMappingSet(rxnIndex);
	if (!existingMappings.empty()) {
		/* A simple compact energy rule has at most one mapping for its weighted
		 * molecule.  Keep the common refresh on the existing tree node and avoid
		 * the iterator/setup work used by the general multi-mapping path. */
		if (existingMappings.size() == 1) {
			int mappingId = *existingMappings.begin();
			MappingSet *mappingSet = reactantTree->getMappingSet(mappingId);
			if (mappingSet != 0 && mappingSet->get(0) != 0 &&
					mappingSet->get(0)->getMolecule() == m) {
				bool mappingChanged = false;
				if (!isForward) {
					mappingChanged = mappingSet->get(1)->getMolecule() !=
							partnerMolecule;
					if (mappingChanged) mappingSet->set(1, partnerMolecule);
				}
				bool rateChanged = reactantTree->updateValue(
						mappingId, evaluateLocalFunctions(mappingSet));
				refreshCompactRateFactor();
				return mappingChanged || rateChanged;
			}
		}
		bool changed = false;
		for (MappingIdSet::const_iterator it = existingMappings.begin();
				it != existingMappings.end(); ++it) {
			MappingSet *mappingSet = reactantTree->getMappingSet(*it);
			if (mappingSet->get(0)->getMolecule() != m)
				changed = true;
			mappingSet->set(0, m);
			if (!isForward) {
				if (mappingSet->get(1)->getMolecule() != partnerMolecule)
					changed = true;
				mappingSet->set(1, partnerMolecule);
			}
			if (reactantTree->updateValue(
						*it, evaluateLocalFunctions(mappingSet)))
				changed = true;
		}
		refreshCompactRateFactor();
		return changed;
	}

	MappingSet *mappingSet = reactantTree->pushNextAvailableMappingSet();
	mappingSet->set(0, m);
	if (!isForward) mappingSet->set(1, partnerMolecule);
	reactantTree->confirmPush(
				mappingSet->getId(), evaluateLocalFunctions(mappingSet));
	m->setRxnListMappingId(rxnIndex, mappingSet->getId());
	refreshCompactRateFactor();
	return true;
}

void EnergyRxnClass::notifyRateFactorChange(
		Molecule *m, int reactantIndex, int rxnListIndex)
{
	DORRxnClass::notifyRateFactorChange(m, reactantIndex, rxnListIndex);
	refreshCompactRateFactor();
}

void EnergyRxnClass::remove(Molecule *m, unsigned int reactantPos)
{
	if (simpleMembership && isForward && reactantPos == 1) {
		if (partnerPool != 0)
			partnerPool->remove(m,
					static_cast<unsigned int>(m->getMolListId()));
		return;
	}
	DORRxnClass::remove(m, reactantPos);
	refreshCompactRateFactor();
}

int EnergyRxnClass::getReactantCount(unsigned int reactantIndex) const
{
	if (simpleMembership && isForward && reactantIndex == 1)
		return partnerPool == 0 ? 0 : partnerPool->size();
	return DORRxnClass::getReactantCount(reactantIndex);
}

int EnergyRxnClass::getCorrectedReactantCount(
		unsigned int reactantIndex) const
{
	if (!(simpleMembership && isForward && reactantIndex == 1))
		return DORRxnClass::getCorrectedReactantCount(reactantIndex);
	if (partnerPool == 0) return 0;
	if ((matchOncePerReactant[reactantIndex] ||
			contextCountsPerComplex[reactantIndex]) &&
			system->isUsingComplex()) {
		std::unordered_set<int> complexes;
		for (int i = 0; i < partnerPool->size(); ++i) {
			Molecule *m = partnerPool->getByIndex(i);
			if (m != 0) complexes.insert(m->getComplexID());
		}
		return static_cast<int>(complexes.size());
	}
	return partnerPool->size();
}

bool EnergyRxnClass::dependsOnEndpoint(
		MoleculeType *targetMoleculeType,
		MoleculeType *changedMoleculeType,
		int changedComponentIndex) const
{
	MoleculeType *weightedType = reactantTemplates[0]->getMoleculeType();
	if (targetMoleculeType == weightedType &&
			changedMoleculeType == weightedType) {
		if (dependencyMaskValid && changedComponentIndex >= 0 &&
				changedComponentIndex < 64) {
			return (weightedDependencyMask &
					(std::uint64_t(1) << changedComponentIndex)) != 0;
		}
		if (changedComponentIndex == reactionCenterComponentIndex)
			return true;
		for (unsigned int ci=0; ci<conditionComponentIndices.size(); ci++) {
			if (changedComponentIndex == conditionComponentIndices[ci])
				return true;
		}
	}

	return targetMoleculeType == partnerMoleculeType &&
			changedMoleculeType == partnerMoleculeType &&
			changedComponentIndex == partnerComponentIndex;
}

bool EnergyRxnClass::shouldUpdateMembership(
		Molecule *m, ReactionClass *firedReaction, bool directProduct) const
{
	if (!simpleMembership || firedReaction == 0 ||
			!firedReaction->usesIncrementalMembership())
		return true;

	IncrementalMembershipChange firedChange;
	if (!firedReaction->getIncrementalMembershipChange(firedChange))
		return true;

	/* A compact binding/unbinding rule changes only the molecules explicitly
	 * mapped by that rule.  The product list may also contain the rest of the
	 * connected complex, but those indirect molecules have no changed local
	 * endpoint that can affect another compact energy membership list. */
	if (!directProduct)
		return false;

	MoleculeType *targetMoleculeType = m->getMoleculeType();
	if (dependsOnEndpoint(targetMoleculeType, firedChange.moleculeType1,
			firedChange.componentIndex1))
		return true;
	if (dependsOnEndpoint(targetMoleculeType, firedChange.moleculeType2,
			firedChange.componentIndex2))
		return true;
	return false;
}

bool EnergyRxnClass::getIncrementalMembershipChange(
		IncrementalMembershipChange &change) const
{
	if (!simpleMembership)
		return false;
	change.moleculeType1 = reactantTemplates[0]->getMoleculeType();
	change.componentIndex1 = reactionCenterComponentIndex;
	change.isBoundAfter1 = isForward;
	change.moleculeType2 = partnerMoleculeType;
	change.componentIndex2 = partnerComponentIndex;
	change.isBoundAfter2 = isForward;
	return true;
}

bool EnergyRxnClass::getCompactMembershipIndexInfo(
		unsigned int reactantPos,
		int &reactionCenterComponent,
		std::uint64_t &contextComponentMask,
		unsigned int &minimumContextComponents) const
{
	/* Only the weighted side has mapping membership that can be filtered by
	 * the changed occupancy mask.  Partner-side membership is a shared pool
	 * count and must continue through the normal reaction list. */
	if (!simpleMembership || reactantPos != (unsigned int)DORreactantIndex ||
			!componentMaskFastPath || reactionCenterComponentIndex < 0)
		return false;

	contextComponentMask = 0;
	for (unsigned int ci = 0; ci < conditionComponentIndices.size(); ++ci) {
		int componentIndex = conditionComponentIndices[ci];
		if (componentIndex < 0 || componentIndex >= 64)
			return false;
		contextComponentMask |= (std::uint64_t(1) << componentIndex);
	}
	reactionCenterComponent = reactionCenterComponentIndex;
	minimumContextComponents = minimumConditionalBits;
	return true;
}

bool EnergyRxnClass::getCompactPartnerPoolInfo(
	unsigned int reactantPos, int &partnerComponent) const
{
	if (!simpleMembership || !isForward || reactantPos != 1 ||
			partnerComponentIndex < 0)
		return false;
	partnerComponent = partnerComponentIndex;
	return true;
}

bool EnergyRxnClass::refreshCompactPartnerPool(
	Molecule *m, unsigned int reactantPos)
{
	if (!simpleMembership || !isForward || reactantPos != 1 ||
			m == 0 || partnerPool == 0)
		return false;
	return partnerPool->refresh(
				m, static_cast<unsigned int>(m->getMolListId()),
				m->isBindingSiteOpen(partnerComponentIndex));
}

bool EnergyRxnClass::shouldUpdateMembershipForChange(
		Molecule *m, const IncrementalMembershipChange &change) const
{
	if (!simpleMembership || m == 0)
		return true;

	MoleculeType *targetMoleculeType = m->getMoleculeType();
	if (targetMoleculeType == partnerMoleculeType &&
			change.moleculeType2 == partnerMoleculeType &&
			change.componentIndex2 == partnerComponentIndex)
		return true;

	MoleculeType *weightedType = reactantTemplates[0]->getMoleculeType();
	if (targetMoleculeType != weightedType ||
			change.moleculeType1 != weightedType)
		return false;

	if (change.componentIndex1 == reactionCenterComponentIndex)
		return true;

	if (change.componentIndex1 < 0 || change.componentIndex1 >= 64)
		return true;
	std::uint64_t changedBit =
			(std::uint64_t(1) << change.componentIndex1);
	if (dependencyMaskValid &&
			(weightedDependencyMask & changedBit) == 0)
		return false;
	if (!componentMaskFastPath) {
		for (unsigned int ci = 0; ci < conditionComponentIndices.size(); ++ci) {
			if (conditionComponentIndices[ci] == change.componentIndex1)
				return true;
		}
		return false;
	}

	std::uint64_t newMask = m->getBoundComponentMask();
	bool observedBound = (newMask & changedBit) != 0;
	if (observedBound != change.isBoundAfter1)
		return true;
	std::uint64_t oldMask = change.isBoundAfter1
			? (newMask & ~changedBit) : (newMask | changedBit);
	for (unsigned int ti = 0; ti < conditionalComponentMasks.size(); ++ti) {
		std::uint64_t requiredMask = conditionalComponentMasks[ti];
		bool wasSatisfied = (oldMask & requiredMask) == requiredMask;
		bool isSatisfied = (newMask & requiredMask) == requiredMask;
		if (wasSatisfied != isSatisfied)
			return true;
	}
	return false;
}

bool EnergyRxnClass::canSkipIndirectMembership(
		ReactionClass *firedReaction) const
{
	if (!simpleMembership || firedReaction == 0 ||
			!firedReaction->usesIncrementalMembership())
		return false;

	const EnergyRxnClass *firedEnergy =
			dynamic_cast<const EnergyRxnClass *>(firedReaction);
	return firedEnergy != 0 && firedEnergy->simpleMembership;
}

bool EnergyRxnClass::canUseDirectProductList() const
{
	if (directProductListDecisionKnown)
		return directProductListSafe;

	bool safe = simpleMembership && system != 0 &&
			!system->hasSpeciesCompartmentPatterns() &&
			/* On-the-fly observables need the complete affected complex; with
			 * -notf they are rebuilt at output time instead. */
			(!system->getOnTheFlyObservables() ||
			 system->getNumOfObsForOutput() == 0) &&
			/* The compact constructor never creates added molecules. */
			transformationSet->getNumOfAddMoleculeTransforms() == 0 &&
			/* Product filters inspect the complete post-transform complexes. */
			!transformationSet->hasProductFilters();

	if (safe) {
		/* The direct list omits every indirect molecule.  Require both that no
		 * Type-II function needs those molecules and that every reaction
		 * registered on every molecule type agrees that an indirect refresh can
		 * be skipped.  This is intentionally conservative because the product
		 * complex is not traversed on this path. */
		for (int i = 0; i < system->getNumOfMoleculeTypes(); ++i) {
			MoleculeType *mt = system->getMoleculeType(i);
			if (mt->getNumOfTypeIIFunctions() > 0 ||
					!mt->canSkipIndirectMembership(
						const_cast<EnergyRxnClass *>(this))) {
				safe = false;
				break;
			}
		}
	}

	directProductListSafe = safe;
	directProductListDecisionKnown = true;
	return safe;
}

bool EnergyRxnClass::checkPreFireConditions(
		MappingSet **mappingSets) const
{
	/* The compact forward constructor creates one binding transformation on
	 * reactant 0 and one empty partner mapping on reactant 1.  If either site
	 * became occupied after membership was indexed, the transformation would
	 * reject the event later; reject it here before the generic fire pipeline. */
	if (!preFireBindingFastPath ||
			mappingSets == 0 || mappingSets[0] == 0 || mappingSets[1] == 0)
		return true;
	Mapping *weightedMapping = mappingSets[0]->get(0);
	Mapping *partnerMapping = mappingSets[1]->get(0);
	if (weightedMapping == 0 || partnerMapping == 0)
		return true;
	Molecule *weightedMolecule = weightedMapping->getMolecule();
	Molecule *partnerMolecule = partnerMapping->getMolecule();
	if (weightedMolecule == 0 || partnerMolecule == 0)
		return true;
	if (reactionCenterComponentIndex >= 0 &&
			reactionCenterComponentIndex < 64 && partnerComponentIndex >= 0 &&
			partnerComponentIndex < 64) {
		std::uint64_t weightedBit =
				(std::uint64_t(1) << reactionCenterComponentIndex);
		std::uint64_t partnerBit =
				(std::uint64_t(1) << partnerComponentIndex);
		return (weightedMolecule->getBoundComponentMask() & weightedBit) == 0 &&
				(partnerMolecule->getBoundComponentMask() & partnerBit) == 0;
	}
	return !weightedMolecule->isBindingSiteBonded(weightedMapping->getIndex()) &&
			!partnerMolecule->isBindingSiteBonded(partnerMapping->getIndex());
}

double EnergyRxnClass::evaluateLocalFunctions(MappingSet *ms)
{
	if (ms == 0 || ms->getNumOfMappings() == 0 || ms->get(0) == 0 ||
			ms->get(0)->getMolecule() == 0) {
		return 0.0;
	}

	Molecule *weightedMolecule = ms->get(0)->getMolecule();
	auto termPartnersMatch = [&](unsigned int ti) -> bool {
		if (!requiresPartnerCheck) return true;
		const std::uint64_t mask = conditionalTerms[ti].conditionMask;
		for (unsigned int ci = 0; ci < conditionComponentIndices.size(); ++ci) {
			if ((mask & (std::uint64_t(1) << ci)) == 0) continue;
			if (!conditionMatchesMolecule(weightedMolecule, ci)) return false;
		}
		return true;
	};
	if (singleConditionalTermFastPath) {
		std::uint64_t boundMask = weightedMolecule->getBoundComponentMask();
		return ((boundMask & conditionalComponentMasks[0]) ==
				conditionalComponentMasks[0] && termPartnersMatch(0))
			? conditionedEnergyRateFactor : baseEnergyRateFactor;
	}
	if (multiConditionalTermFastPath) {
		std::uint64_t boundMask = weightedMolecule->getBoundComponentMask();
		unsigned int activeTerms = 0;
		for (unsigned int ti = 0; ti < conditionalTerms.size(); ++ti) {
			std::uint64_t requiredMask = conditionalComponentMasks[ti];
			if ((boundMask & requiredMask) == requiredMask && termPartnersMatch(ti))
				activeTerms |= (1u << ti);
		}
		return conditionalRateFactors[activeTerms];
	}

	double deltaG = baseEnergy;
	if (componentMaskFastPath && !requiresPartnerCheck) {
		std::uint64_t boundMask = weightedMolecule->getBoundComponentMask();
		for (unsigned int ti=0; ti<conditionalTerms.size(); ti++) {
			std::uint64_t requiredMask = conditionalComponentMasks[ti];
			if ((boundMask & requiredMask) == requiredMask)
				deltaG += conditionalTerms[ti].energyValue;
		}
	} else {
		std::uint64_t conditionMask = 0;
		for (unsigned int ci=0; ci<conditionComponentIndices.size(); ci++) {
			if (conditionMatchesMolecule(weightedMolecule, ci))
				conditionMask |= (std::uint64_t(1) << ci);
		}
		for (const auto &term : conditionalTerms) {
			if ((conditionMask & term.conditionMask) == term.conditionMask)
				deltaG += term.energyValue;
		}
	}

	/* DOR's base rate carries exp(-Ea0/RT); this factor carries only the
	 * context-dependent Arrhenius contribution. */
	double energyCoefficient = isForward ? phi : (phi - 1.0);
	return exp(-(energyCoefficient * deltaG) / RT);
}

void EnergyRxnClass::pickMappingSets(double random_A_number) const
{
	if (!(simpleMembership && isForward && n_reactants == 2 &&
			DORreactantIndex == 0)) {
		DORRxnClass::pickMappingSets(random_A_number);
		return;
	}

	int partnerCount = partnerPool == 0 ? 0 : partnerPool->size();
	if (partnerCount == 0) return;
	int partnerIndex = system->getRNG().random_int(0, partnerCount);
	compactPartnerMappingSet->set(
			0, partnerPool->getByIndex(static_cast<unsigned int>(partnerIndex)));
	mappingSet[1] = compactPartnerMappingSet;

	double rateFactorMultiplier = baseRate * static_cast<double>(partnerCount);
	if (random_A_number < 0)
		random_A_number = system->getRNG().random(rateFactorMultiplier * compactRateFactor);
	reactantTree->pickReactantFromValue(
			mappingSet[DORreactantIndex], random_A_number,
			rateFactorMultiplier);
}

double EnergyRxnClass::exactRuleMonkey_a()
{
	if (totalRateFlag) {
		double exact_a = baseRate;
		for (unsigned int i = 0; i < n_reactants; i++) {
			if (getCorrectedReactantCount(i) == 0) exact_a = 0.0;
		}
		return exact_a;
	}

	if (compactFactorizedPropensity) {
		if (compactForwardPartnerPropensity) {
			return baseRate * compactRateFactor *
					static_cast<double>(partnerPool == 0 ? 0 : partnerPool->size());
		}
		if (compactReversePropensity) {
			return baseRate * compactRateFactor;
		}
	}

	if (n_reactants == 2 && DORreactantIndex == 0 && partnerPool != 0) {
		return baseRate * reactantTree->getRateFactorSum() *
				static_cast<double>(partnerPool->size());
	}

	return DORRxnClass::exactRuleMonkey_a();
}

void EnergyRxnClass::pickRuleMonkeyMappingSets(double random_A_number) const
{
	if (n_reactants != 2 || DORreactantIndex != 0 || partnerPool == 0) {
		DORRxnClass::pickRuleMonkeyMappingSets(random_A_number);
		return;
	}

	int partnerCount = partnerPool->size();
	if (partnerCount == 0 || reactantTree->size() == 0)
		return;

	double drawVal = system->getRNG().random(reactantTree->getRateFactorSum());
	reactantTree->pickReactantFromValue(mappingSet[0], drawVal, 1.0);
	int partnerIndex = system->getRNG().random_int(0, partnerCount);
	compactPartnerMappingSet->set(
			0, partnerPool->getByIndex(static_cast<unsigned int>(partnerIndex)));
	mappingSet[1] = compactPartnerMappingSet;
}


/*
 * DOR2RxnClass
 */

DOR2RxnClass::DOR2RxnClass(
		string name,
		double baseRate,
		string baseRateName,
		TransformationSet *transformationSet,
		CompositeFunction *function1,
		CompositeFunction *function2,
		vector <string> &lfArgumentPointerNameList1,
		vector <string> &lfArgumentPointerNameList2,
		System *s
	) : ReactionClass(name,baseRate,baseRateName,transformationSet,s)
{
	// bngsim: as in DORRxnClass, a factor that reads no local function would
	// never be updated on a molecule.
	if(!function1->readsLocalFunction() || !function2->readsLocalFunction()) {
		throw std::runtime_error("DOR2RxnClass " + name + ": a factor of the rate law takes a tagged molecule as an argument but reads no local function, so its rate on a molecule would never be updated");
	}

	//////////////////////////////////////////////////////////////////////////////////////////
	//Step 1: Find the DOR reactants, and make sure there are exactly 2.  DOR reactants
	//can be found because they have a LocalFunctionPointer Transformation that keeps
	//information about the pointer onto either a reactant species or a particular molecule
	//in the pattern.
	DORreactantIndex1 = -1;
	DORreactantIndex2 = -1;
	for (int r=0; (unsigned)r<n_reactants; r++) {

		for (int i=0; i < transformationSet->getNumOfTransformations(r); i++) {

			Transformation *transform = transformationSet->getTransformation(r,i);
			if((unsigned)transform->getType()==TransformationFactory::LOCAL_FUNCTION_REFERENCE) {

				if (DORreactantIndex1 ==-1){
					if ( transformationSet->getTemplateMolecule(r)->getMoleculeType()->isPopulationType() )
					{   // DOR reactant is a population!
						cout<<"Error when creating DOR2RxnClass: "<<name<<endl;
						cout<<"DOR reactant1 cannot be a population type."<<endl;
						exit(1);
					}

					DORreactantIndex1 = r;
				}
				else if (DORreactantIndex1 == r) {
					// this is ok
				}
				else if (DORreactantIndex2 ==-1) {
					if ( transformationSet->getTemplateMolecule(r)->getMoleculeType()->isPopulationType() ) {
						// DOR reactant is a population!
						cout<<"Error when creating DOR2RxnClass: "<<name<<endl;
						cout<<"DOR reactant2 cannot be a population type."<<endl;
						exit(1);
					}

					DORreactantIndex2 = r;
				}
				else if (DORreactantIndex2 == r) {
					// this is ok
				}
				else {
					cout<<"Error when creating DOR2RxnClass: "<<name<<endl;
					cout<<"DOR2 reactions only support two DOR reactants."<<endl;
					exit(1);
				}
			}
		}
	}

	if (DORreactantIndex1==-1 || DORreactantIndex2==-1) {
		cout<<"Error when creating DOR2RxnClass: "<<name<<endl;
		cout<<"DOR2RxnClass requires pointers into two different reactant patterns, but fewer than 2 were found!"<<endl;
		exit(1);
	}



	//////////////////////////////////////////////////////////////////////////////////////////
	//Step 2: Some bookkeeping so that we can quickly get the function values from a mapping set
	// Now that we have found the DOR reactant, which can potentially have multiple functions, lets
	// figure out which functions apply to which

	// DOR reactant1
	//Array to double check that we have used all pointer references we have created
	bool *hasMatched1 = new bool [transformationSet->getNumOfTransformations(DORreactantIndex1)];
	for (int i=0; i<transformationSet->getNumOfTransformations(DORreactantIndex1); i++) hasMatched1[i]=false;

	//make sure that we have the right number of functions and argument names
	if((unsigned)function1->getNumOfArgs()!=lfArgumentPointerNameList1.size()) {
		cout<<"Error when creating DOR2RxnClass: "<<name<<endl;
		cout<<"Number of arguments in function1 and LocalFunctionArgumentPointerList1 size do not match!"<<endl;
		exit(1);
	}

	n_argMolecules1=lfArgumentPointerNameList1.size();
	argIndexIntoMappingSet1 =  new int [n_argMolecules1];
	argMappedMolecule1 = new Molecule *[n_argMolecules1];
	argScope1 = new int [n_argMolecules1];

	for(int i=0; i<(int)lfArgumentPointerNameList1.size(); i++) {
		//Now search for the function argument...
		bool match = false;
		for(int k=0; k<transformationSet->getNumOfTransformations(DORreactantIndex1); k++) {
			Transformation *transform = transformationSet->getTransformation(DORreactantIndex1,k);
			if((unsigned)transform->getType()==TransformationFactory::LOCAL_FUNCTION_REFERENCE) {
				LocalFunctionReference *lfr = static_cast<LocalFunctionReference*>(transform);
				if(lfr->getPointerName()==lfArgumentPointerNameList1.at(i)) {
					//If we got here, we found a match, so remember the index of the transformation
					//so we can quickly get the value of the function for any mapping object we try
					//to push on the reactant Tree.

					argIndexIntoMappingSet1[i] =  k;
					argMappedMolecule1[i] = 0;
					argScope1[i] = lfr->getFunctionScope();
					if(argScope1[i]==LocalFunction::SPECIES) {
						argIndexIntoMappingSet1[i] = speciesScopeMapping(reactantTemplates[DORreactantIndex1],k);
					}

					hasMatched1[k]=true;
					match=true;
				}
			}
		}
		if(!match){  //If there was no match found, then we've got issues...
			cout<<"Error when creating DOR2 reaction: "<<name<<endl;
			cout<<"Could not find a match in the templateMolecules for a pointer reference to species/molecule: ";
			cout<<lfArgumentPointerNameList1.at(i)<<endl;
			exit(1);
		}
	}

	//Just send out a warning if we didn't use one of the pointer references we were given
	for(int k=0; k<transformationSet->getNumOfTransformations(DORreactantIndex1); k++) {
		Transformation *transform = transformationSet->getTransformation(DORreactantIndex1,k);
		if((unsigned)transform->getType()==TransformationFactory::LOCAL_FUNCTION_REFERENCE) {
			if(!hasMatched1[k]) {
				cout<<endl<<"Warning!  when creating DOR2RxnClass: "<<name<<endl;
				cout<<"Pointer reference: "<<  static_cast<LocalFunctionReference*>(transform)->getPointerName();
				cout<<" that was provided is not used in the local function definition."<<endl;
			}
		}
	}
    // done with DOR reactant 1
	delete [] hasMatched1;


	// DOR reactant2
	//Array to double check that we have used all pointer references we have created
	bool *hasMatched2 = new bool [transformationSet->getNumOfTransformations(DORreactantIndex2)];
	for (int i=0; i<transformationSet->getNumOfTransformations(DORreactantIndex2); i++) hasMatched2[i]=false;

	//make sure that we have the right number of functions and argument names
	if((unsigned)function2->getNumOfArgs()!=lfArgumentPointerNameList2.size()) {
		cout<<"Error when creating DOR2RxnClass: "<<name<<endl;
		cout<<"Number of arguments in function2 and LocalFunctionArgumentPointerList2 size do not match!"<<endl;
		exit(1);
	}

	n_argMolecules2=lfArgumentPointerNameList2.size();
	argIndexIntoMappingSet2 =  new int [n_argMolecules2];
	argMappedMolecule2 = new Molecule *[n_argMolecules2];
	argScope2 = new int [n_argMolecules2];

	for(int i=0; i<(int)lfArgumentPointerNameList2.size(); i++) {
		//Now search for the function argument...
		bool match = false;
		for(int k=0; k<transformationSet->getNumOfTransformations(DORreactantIndex2); k++) {
			Transformation *transform = transformationSet->getTransformation(DORreactantIndex2,k);
			if((unsigned)transform->getType()==TransformationFactory::LOCAL_FUNCTION_REFERENCE) {
				LocalFunctionReference *lfr = static_cast<LocalFunctionReference*>(transform);
				if(lfr->getPointerName()==lfArgumentPointerNameList2.at(i)) {
					//If we got here, we found a match, so remember the index of the transformation
					//so we can quickly get the value of the function for any mapping object we try
					//to push on the reactant Tree.

					argIndexIntoMappingSet2[i] =  k;
					argMappedMolecule2[i] = 0;
					argScope2[i] = lfr->getFunctionScope();
					if(argScope2[i]==LocalFunction::SPECIES) {
						argIndexIntoMappingSet2[i] = speciesScopeMapping(reactantTemplates[DORreactantIndex2],k);
					}

					hasMatched2[k]=true;
					match=true;
				}
			}
		}
		if(!match){  //If there was no match found, then we've got issues...
			cout<<"Error when creating DOR2 reaction: "<<name<<endl;
			cout<<"Could not find a match in the templateMolecules for a pointer reference to species/molecule: ";
			cout<<lfArgumentPointerNameList2.at(i)<<endl;
			exit(1);
		}
	}



	//Just send out a warning if we didn't use one of the pointer references we were given
	for(int k=0; k<transformationSet->getNumOfTransformations(DORreactantIndex2); k++) {
		Transformation *transform = transformationSet->getTransformation(DORreactantIndex2,k);
		if((unsigned)transform->getType()==TransformationFactory::LOCAL_FUNCTION_REFERENCE) {
			if(!hasMatched2[k]) {
				cout<<endl<<"Warning!  when creating DOR2RxnClass: "<<name<<endl;
				cout<<"Pointer reference: "<<  static_cast<LocalFunctionReference*>(transform)->getPointerName();
				cout<<" that was provided is not used in the local function definition."<<endl;
			}
		}
	}
    // done with DOR reactant 2
	delete [] hasMatched2;


	//////////////////////////////////////////////////////////////////////////////////////////
	///  Step 3: Wheh! now we can finally get on the business of creating the reactant lists
	///  and the reactant tree and setting the usual reactionClass parameters

	//Remember that we are a DOR ReactionClass
	this->reactionType = ReactionClass::DOR2_RXN;

	//Set up the reactant trees
	reactantTree1 = new ReactantTree(this->DORreactantIndex1,transformationSet,32,this->system);
	reactantTree2 = new ReactantTree(this->DORreactantIndex2,transformationSet,32,this->system);

	//Set up the reactantLists
	reactantLists = new ReactantList *[n_reactants];
	for (unsigned int r=0; r<n_reactants; r++) {
		if( (signed)r!=this->DORreactantIndex1  &&  (signed)r!=this->DORreactantIndex2 )
			reactantLists[r]=(new ReactantList(r,transformationSet,25,this->system));
		else
			reactantLists[r]=0;
	}

	//Initialize a to zero
	this->a=0;

	//Set the actual functions
	this->cf1 = function1;
	this->cf2 = function2;

	//Add type I molecule dependencies, so that when this function
	//is reevaluated on a molecule, the molecule knows to update this reaction.
	//This is only necessary for the DOR reactants.
	cf1->addTypeIMoleculeDependency( reactantTemplates[DORreactantIndex1]->getMoleculeType(), argScope1 );
	cf2->addTypeIMoleculeDependency( reactantTemplates[DORreactantIndex2]->getMoleculeType(), argScope2 );

}


DOR2RxnClass::~DOR2RxnClass() {

	for(unsigned int r=0; r<n_reactants; r++) {
		if( r != DORreactantIndex1  && 	r != DORreactantIndex2 )
			delete reactantLists[r];
	}

	delete [] reactantLists;

	delete reactantTree1;
	delete reactantTree2;

	delete [] argIndexIntoMappingSet1;
	delete [] argIndexIntoMappingSet2;
	delete [] argMappedMolecule1;
	delete [] argMappedMolecule2;
	delete [] argScope1;
	delete [] argScope2;
}


void DOR2RxnClass::init() {

	//Here we have to tell the molecules that they are part of this function
	//and for single molecule functions, we have to tell them also that they are in
	//this function, so they need to update thier value should they be transformed
	for(unsigned int r=0; r<n_reactants; r++)
	{
		reactantTemplates[r]->getMoleculeType()->addReactionClass(this,r);
	}
}


void DOR2RxnClass::remove(Molecule *m, unsigned int reactantPos)
{
	// removing molecule from a DOR!!
	if(reactantPos==(unsigned)this->DORreactantIndex1){
		// handle the DOR reactant1; m can hold more than one match
		int rxnIndex = m->getMoleculeType()->getRxnIndex(this,reactantPos);
		removeAllMatches(m,rxnIndex,reactantTree1);
	}
	else if (reactantPos==(unsigned)this->DORreactantIndex2){
		// handle the DOR reactant2
		int rxnIndex = m->getMoleculeType()->getRxnIndex(this,reactantPos);
		removeAllMatches(m,rxnIndex,reactantTree2);
	}
	else {
		// handle it normally...
		ReactantList *rl = reactantLists[reactantPos];
		int rxnIndex = m->getMoleculeType()->getRxnIndex(this,reactantPos);
		removeAllMatches(m,rxnIndex,rl);
	}
}


bool DOR2RxnClass::tryToAdd(Molecule *m, unsigned int reactantPos) {
	if (system != 0 && system->isProfilingEnabled())
		system->recordProfileMatchCandidate();

	// see BasicRxnClass::tryToAdd() (#156)
	if (contextCountsPerComplex[reactantPos]) {
		int cSize = m->getComplex()->getComplexSize();
		if (reactantPos == (unsigned)this->DORreactantIndex1) {
			reactantTree1->noteMappedComplexSize(cSize);
		} else if (reactantPos == (unsigned)this->DORreactantIndex2) {
			reactantTree2->noteMappedComplexSize(cSize);
		} else {
			reactantLists[reactantPos]->noteMappedComplexSize(cSize);
		}
	}

	// adding molecule to DOR2RxnClass
	if (reactantPos==(unsigned)this->DORreactantIndex1) {

		// handle the DOR reactant
		int rxnIndex = m->getMoleculeType()->getRxnIndex(this,reactantPos);

		if(reactantTree1->getHasClonedMappings()) {
			removeAllMatches(m,rxnIndex,reactantTree1);
		}

		if(reactantMayFork[reactantPos]) {
			// m can hold more than one match, each with its rate factor
			// evaluated afresh (see DORRxnClass::tryToAdd())
			MappingIdSet deleteMs = m->getRxnListMappingSet(rxnIndex);
			comparisonResult = reactantTemplates[reactantPos]->compareAll(m,reactantTree1,symmetricMappingSet);
			for(vector<MappingSet *>::iterator it=symmetricMappingSet.begin();it!=symmetricMappingSet.end();++it){
				double localFunctionValue = evaluateLocalFunctions1(*it);
				reactantTree1->confirmPush((*it)->getId(),localFunctionValue);
				m->setRxnListMappingId(rxnIndex,(*it)->getId());
			}
			for(MappingIdSet::iterator it=deleteMs.begin();it!=deleteMs.end(); ++it){
				m->deleteRxnListMappingId(rxnIndex,*it);
				reactantTree1->removeMappingSet(*it);
			}
		}
		else if(m->getRxnListMappingId(rxnIndex)>=0) {
			// was in the tree, so checking if we should remove
			if(!reactantTemplates[reactantPos]->compare(m)) {
				// removing
				reactantTree1->removeMappingSet(m->getRxnListMappingId(rxnIndex));
				m->setRxnListMappingId(rxnIndex,Molecule::NOT_IN_RXN);
			} else {}
		} else {
			// wasn't in the tree, so trying to push and compare
			MappingSet *ms = reactantTree1->pushNextAvailableMappingSet();
			comparisonResult = reactantTemplates[reactantPos]->compare(m,reactantTree1,ms);
			if(!comparisonResult) {
			//if(!reactantTemplates[reactantPos]->compare(m,reactantTree1,ms)) {
				reactantTree1->removeMappingSet(ms->getId());
			} else {
				//we are keeping it, so evaluate the function and confirm the push
				double localFunctionValue = evaluateLocalFunctions1(ms);
				reactantTree1->confirmPush(ms->getId(),localFunctionValue);
				m->setRxnListMappingId(rxnIndex,ms->getId());
			}
		}
	}
	else if (reactantPos==(unsigned)this->DORreactantIndex2) {

		// handle the DOR reactant
		int rxnIndex = m->getMoleculeType()->getRxnIndex(this,reactantPos);

		if(reactantTree2->getHasClonedMappings()) {
			removeAllMatches(m,rxnIndex,reactantTree2);
		}

		if(reactantMayFork[reactantPos]) {
			// m can hold more than one match, each with its rate factor
			// evaluated afresh (see DORRxnClass::tryToAdd())
			MappingIdSet deleteMs = m->getRxnListMappingSet(rxnIndex);
			comparisonResult = reactantTemplates[reactantPos]->compareAll(m,reactantTree2,symmetricMappingSet);
			for(vector<MappingSet *>::iterator it=symmetricMappingSet.begin();it!=symmetricMappingSet.end();++it){
				double localFunctionValue = this->evaluateLocalFunctions2(*it);
				reactantTree2->confirmPush((*it)->getId(),localFunctionValue);
				m->setRxnListMappingId(rxnIndex,(*it)->getId());
			}
			for(MappingIdSet::iterator it=deleteMs.begin();it!=deleteMs.end(); ++it){
				m->deleteRxnListMappingId(rxnIndex,*it);
				reactantTree2->removeMappingSet(*it);
			}
		}
		else if(m->getRxnListMappingId(rxnIndex)>=0) {
			// was in the tree, so checking if we should remove
			if(!reactantTemplates[reactantPos]->compare(m)) {
				// removing
				reactantTree2->removeMappingSet(m->getRxnListMappingId(rxnIndex));
				m->setRxnListMappingId(rxnIndex,Molecule::NOT_IN_RXN);
			} else {}
		} else {
			// wasn't in the tree, so trying to push and compare
			MappingSet *ms = reactantTree2->pushNextAvailableMappingSet();
			comparisonResult = reactantTemplates[reactantPos]->compare(m,reactantTree2,ms);
			if(!comparisonResult){
			//if(!reactantTemplates[reactantPos]->compare(m,reactantTree2,ms)) {
				reactantTree2->removeMappingSet(ms->getId());
			} else {
				//we are keeping it, so evaluate the function and confirm the push
				double localFunctionValue = this->evaluateLocalFunctions2(ms);
				reactantTree2->confirmPush(ms->getId(),localFunctionValue);
				m->setRxnListMappingId(rxnIndex,ms->getId());
			}
		}
	}
	else {
		//Get the specified reactantList
		ReactantList *rl = reactantLists[reactantPos];
		int rxnIndex = m->getMoleculeType()->getRxnIndex(this,reactantPos);

		if(rl->getHasClonedMappings()) {
			removeAllMatches(m,rxnIndex,rl);
		}

		//Here we get the standard update...
		if(reactantMayFork[reactantPos]) {
			//m can hold more than one match (see BasicRxnClass::tryToAdd())
			updateListMatches(m,reactantPos,rl,rxnIndex);
		}
		else if(m->getRxnListMappingId(rxnIndex)>=0) //If we are in this reaction...
		{
			if(!reactantTemplates[reactantPos]->compare(m)) {
				rl->removeMappingSet(m->getRxnListMappingId(rxnIndex));
				m->setRxnListMappingId(rxnIndex,Molecule::NOT_IN_RXN);
			}

		} else {
			//Try to map it!
			MappingSet *ms = rl->pushNextAvailableMappingSet();
			comparisonResult = reactantTemplates[reactantPos]->compare(m,rl,ms);
			if(!comparisonResult) {
				//we must remove, if we did not match.  This will also remove
				//everything that was cloned off of the mapping set
				rl->removeMappingSet(ms->getId());
			} else {
				m->setRxnListMappingId(rxnIndex,ms->getId());
			}
		}
	}
	return true;
}


int DOR2RxnClass::getReactantCount(unsigned int reactantIndex) const
{
	if (reactantIndex==(unsigned)this->DORreactantIndex1) {
		return reactantTree1->size();
	}
	if (reactantIndex==(unsigned)this->DORreactantIndex2) {
		return reactantTree2->size();
	}
	return isPopulationType[reactantIndex] ?
		       reactantLists[reactantIndex]->getPopulation()
	         : reactantLists[reactantIndex]->size();
}


int DOR2RxnClass::getCorrectedReactantCount(unsigned int reactantIndex) const
{
	if (reactantIndex==(unsigned)DORreactantIndex1) {
		return contextCountsPerComplex[reactantIndex]
		         ? countDistinctComplexes(reactantTree1, system) : reactantTree1->size();
	}
	else if (reactantIndex==(unsigned)DORreactantIndex2) {
		return contextCountsPerComplex[reactantIndex]
		         ? countDistinctComplexes(reactantTree2, system) : reactantTree2->size();
	}

	// contextCountsPerComplex counts a reactant the rule never transforms once
	// per complex, which is how BNG counts one.  A MatchOnce reactant is counted
	// once per match like any other, and fire() thins a pick of it back to once
	// per complex.  (This count never collapsed it: a list notes that its matches
	// may share a complex only for a context reactant.)
	if (contextCountsPerComplex[reactantIndex] && !isPopulationType[reactantIndex]) {
		return countDistinctComplexes(reactantLists[reactantIndex], system);
	}

	return isPopulationType[reactantIndex] ?
			   std::max( reactantLists[reactantIndex]->getPopulation()
			             - identicalPopCountCorrection[reactantIndex], 0 )
			 : reactantLists[reactantIndex]->size();
}



//This function takes a given mappingset and looks up the value of its local
//functions based on the local functions that were defined
double DOR2RxnClass::evaluateLocalFunctions1(MappingSet *ms)
{
	//Go through each function, and set the value of the function

	//Grab the molecules needed for the local function to evaluate
	for(int i=0; i < n_argMolecules1; i++) {
		argMappedMolecule1[i] = ms->get(argIndexIntoMappingSet1[i])->getMolecule();
	}

	// done setting molecules, so now calling the composite function evaluate method
	int * reactantCounts = new int[n_reactants];
	for(unsigned int r=0; r<n_reactants; r++) {
		if(r==(unsigned int)DORreactantIndex1) {
			reactantCounts[r] = reactantTree1->size();
		}
		else if(r==(unsigned int)DORreactantIndex2) {
			reactantCounts[r] = reactantTree2->size();
		}
		else {
			reactantCounts[r] = reactantLists[r]->size();
		}
	}

	double value = cf1->evaluateOn(argMappedMolecule1, argScope1, reactantCounts, n_reactants);

	delete [] reactantCounts;
	if (value * baseRate < 0) notePendingNegativeRateFactor();
	return value;
}


//This function takes a given mappingset and looks up the value of its local
//functions based on the local functions that were defined
double DOR2RxnClass::evaluateLocalFunctions2(MappingSet *ms)
{
	//Go through each function, and set the value of the function

	//Grab the molecules needed for the local function to evaluate
	for (int i=0; i < n_argMolecules2; i++) {
		argMappedMolecule2[i] = ms->get(argIndexIntoMappingSet2[i])->getMolecule();
	}

	// done setting molecules, so now calling the composite function evaluate method
	int * reactantCounts = new int[n_reactants];
	for(unsigned int r=0; r<n_reactants; r++) {
		if(r==DORreactantIndex1) {
			reactantCounts[r] = reactantTree1->size();
		}
		else if(r==this->DORreactantIndex2) {
			reactantCounts[r] = reactantTree2->size();
		}
		else {
			reactantCounts[r] = reactantLists[r]->size();
		}
	}

	double value = cf2->evaluateOn(argMappedMolecule2, argScope2, reactantCounts, n_reactants);

	delete [] reactantCounts;
	if (value * baseRate < 0) notePendingNegativeRateFactor();
	return value;
}


double DOR2RxnClass::update_a() {
	if (useRuleMonkey) {
		a = exactRuleMonkey_a();
		return a;
	}
	a = baseRate;
	for (unsigned int i=0; i<n_reactants; i++) {
		// as in DORRxnClass::update_a(), a DOR reactant's propensity comes from its
		// rate factor sum, so that is where per-complex counting goes
		if (i==(unsigned int)DORreactantIndex1) {
			a *= contextCountsPerComplex[i]
			       ? perComplexRateFactorSum(reactantTree1)
			       : reactantTree1->getRateFactorSum();
		}
		else if (i==(unsigned int)DORreactantIndex2) {
			a *= contextCountsPerComplex[i]
			       ? perComplexRateFactorSum(reactantTree2)
			       : reactantTree2->getRateFactorSum();
		}
		else {
			a*=(double)getCorrectedReactantCount(i);
		}
	}
	return a;
}


double DOR2RxnClass::exactRuleMonkey_a()
{
	// Match RuleMonkey 3.x (FunctionProduct / DOR2 path):
	// Propensity is S1 * S2 * baseRate (where baseRate carries symmetry_factor);
	// same-molecule and same-complex draws are rejected as null events in
	// TransformationSet::checkMolecularity().
	if (this->totalRateFlag) {
		double exact_a = baseRate;
		for (unsigned int i = 0; i < n_reactants; i++) {
			if (getCorrectedReactantCount(i) == 0) exact_a = 0.0;
		}
		return exact_a;
	}

	double exact_a = baseRate;
	for (unsigned int i = 0; i < n_reactants; i++) {
		if (i == (unsigned int)DORreactantIndex1) {
			exact_a *= contextCountsPerComplex[i]
			             ? perComplexRateFactorSum(reactantTree1)
			             : reactantTree1->getRateFactorSum();
		} else if (i == (unsigned int)DORreactantIndex2) {
			exact_a *= contextCountsPerComplex[i]
			             ? perComplexRateFactorSum(reactantTree2)
			             : reactantTree2->getRateFactorSum();
		} else {
			exact_a *= (double)getCorrectedReactantCount(i);
		}
	}
	return exact_a;
}


void DOR2RxnClass::pickRuleMonkeyMappingSets(double random_A_number) const
{
	auto pickTree = [&](ReactantTree *tree, int dorIndex) {
		if (contextCountsPerComplex[dorIndex] && tree->mayShareComplexes()) {
			std::set<int> seen;
			static thread_local std::vector<MappingSet*> reps;
			static thread_local std::vector<double> weights;
			reps.clear();
			weights.clear();
			double totalW = 0.0;
			int sz = tree->size();
			for (int i = 0; i < sz; ++i) {
				MappingSet *ms = tree->getMappingSetByIndex(i);
				if (!ms || ms->getNumOfMappings() == 0) continue;
				Mapping *m = ms->get(0);
				if (!m || !m->getMolecule()) continue;
				if (seen.insert(m->getMolecule()->getComplexID()).second) {
					double w = tree->getRateFactor(i);
					reps.push_back(ms);
					weights.push_back(w);
					totalW += w;
				}
			}
			if (!reps.empty() && totalW > 0.0) {
				double r = system->getRNG().random(totalW);
				double cum = 0.0;
				size_t chosen = reps.size() - 1;
				for (size_t k = 0; k < reps.size(); ++k) {
					cum += weights[k];
					if (r <= cum) { chosen = k; break; }
				}
				mappingSet[dorIndex] = reps[chosen];
				return;
			}
		}
		double randNumber = system->getRNG().random(tree->getRateFactorSum());
		tree->pickReactantFromValue(mappingSet[dorIndex], randNumber, 1.0);
	};

	for (unsigned int i = 0; i < n_reactants; i++) {
		if (i != (unsigned)DORreactantIndex1 && i != (unsigned)DORreactantIndex2) {
			if (isPopulationType[i]) {
				reactantLists[i]->pickRandomFromPopulation(mappingSet[i], system->getRNG());
			} else if (contextCountsPerComplex[i] && reactantLists[i]->mayShareComplexes()) {
				static thread_local std::vector<MappingSet*> reps;
				collectReactantRepresentatives(reactantLists[i], true, reps);
				if (!reps.empty()) {
					int idx = system->getRNG().random_int(0, (int)reps.size());
					mappingSet[i] = reps[idx];
				} else {
					reactantLists[i]->pickRandom(mappingSet[i], system->getRNG());
				}
			} else {
				reactantLists[i]->pickRandom(mappingSet[i], system->getRNG());
			}
		}
	}

	pickTree(reactantTree1, DORreactantIndex1);
	pickTree(reactantTree2, DORreactantIndex2);
}

void DOR2RxnClass::pickMappingSets(double randNumber) const
{
	if (useRuleMonkey) {
		pickRuleMonkeyMappingSets(randNumber);
		return;
	}
	//here we cannot just select a random molecule.  This is where all of our hard
	//(as well as all the other reactants.  So here we go...
	//double rateFactorMultiplier = baseRate;
	for(unsigned int i=0; i<n_reactants; i++) {
		if( i!=(unsigned)DORreactantIndex1 && i!=(unsigned)DORreactantIndex2) {
			if ( isPopulationType[i] ) {
				reactantLists[i]->pickRandomFromPopulation(mappingSet[i], system->getRNG());
			} else if (contextCountsPerComplex[i]) {
				// bngsim: once per complex, as getCorrectedReactantCount() counts it
				pickOncePerComplex(reactantLists[i], mappingSet[i], system);
			} else {
				reactantLists[i]->pickRandom(mappingSet[i], system->getRNG());
			}
			//rateFactorMultiplier*=getReactantCount(i);
		}
	}

	// bngsim: a tagged reactant the rule does not change is summed once per
	// complex in update_a(), so it is drawn on those terms.
	if (contextCountsPerComplex[DORreactantIndex1]
			&& countDistinctComplexes(reactantTree1, system) < reactantTree1->size()) {
		double value = system->getRNG().random(perComplexRateFactorSum(reactantTree1));
		mappingSet[DORreactantIndex1] = pickFromTreeOncePerComplex(reactantTree1, value);
	} else {
		double randNumber1 = system->getRNG().random( reactantTree1->getRateFactorSum() );
		reactantTree1->pickReactantFromValue( mappingSet[DORreactantIndex1], randNumber1, 1.0);
	}

	if (contextCountsPerComplex[DORreactantIndex2]
			&& countDistinctComplexes(reactantTree2, system) < reactantTree2->size()) {
		double value = system->getRNG().random(perComplexRateFactorSum(reactantTree2));
		mappingSet[DORreactantIndex2] = pickFromTreeOncePerComplex(reactantTree2, value);
	} else {
		double randNumber2 = system->getRNG().random( reactantTree2->getRateFactorSum() );
		reactantTree2->pickReactantFromValue( mappingSet[DORreactantIndex2], randNumber2, 1.0);
	}

}


void DOR2RxnClass::notifyRateFactorChange(Molecule * m, int reactantIndex, int rxnListIndex) {
	if (reactantIndex==DORreactantIndex1) {
		double newValue = evaluateLocalFunctions1(reactantTree1->getMappingSet(rxnListIndex));
		reactantTree1->updateValue(rxnListIndex,newValue);
	}
	else if (reactantIndex==DORreactantIndex2) {
		double newValue = evaluateLocalFunctions2(reactantTree2->getMappingSet(rxnListIndex));
		reactantTree2->updateValue(rxnListIndex,newValue);
	}
	else {
		cout<<"Internal Error in DORRxnClass::notifyRateFactorChange!!  : trying to change a rate\n";
		cout<<"factor of a non-DOR reactant.  That means this function was called in error!\n";
		exit(1);
	}
}


void DOR2RxnClass::printDetails() const
{
	cout<<"DOR2RxnClass: " << name <<"  ( baseRate="<<baseRate<<",  a="<<a<<", fired="<<fireCounter<<" times )"<<endl;
	for(unsigned int r=0; r<n_reactants; r++)
	{
		if( r==(unsigned)DORreactantIndex1) {
			cout<<"      -(DOR1) |"<< getReactantCount(r)<<" mappings|\t";
			cout<<reactantTemplates[r]->getPatternString()<<"\n";
			cout<<"             (rateFactorSum="<<reactantTree1->getRateFactorSum();
			cout<<")."<<endl;
		}
		else if( r==(unsigned)DORreactantIndex2) {
			cout<<"      -(DOR2) |"<< getReactantCount(r)<<" mappings|\t";
			cout<<reactantTemplates[r]->getPatternString()<<"\n";
			cout<<"             (rateFactorSum="<<reactantTree2->getRateFactorSum();
			cout<<")."<<endl;
		} else {
			cout<<"      -|"<< getReactantCount(r)<<" mappings|\t";
			cout<<reactantTemplates[r]->getPatternString()<<"\n";

		}
	}

	if (n_reactants==0)
		cout << "      >No Reactants: so this rule either creates new species or does nothing."<<endl;
}
