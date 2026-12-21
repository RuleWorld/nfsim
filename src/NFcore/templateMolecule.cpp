#include <algorithm>
#include <functional>
#include <iostream>
#include <sstream>

#include "templateMolecule.hh"
#include "compartment.hh"

using namespace std;
using namespace NFcore;



queue <TemplateMolecule *> TemplateMolecule::q;
queue <int> TemplateMolecule::d;
vector <TemplateMolecule *>::iterator TemplateMolecule::tmVecIter;
list <TemplateMolecule *>::iterator TemplateMolecule::tmIter;

int TemplateMolecule::TotalTemplateMoleculeCount=0;

// Iteration counter to prevent infinite loops in disjoint pattern matching
int TemplateMolecule::s_disjointIterCount = 0;
bool TemplateMolecule::s_inDisjointMatch = false;
std::unordered_set<std::pair<TemplateMolecule*, Molecule*>, PairHasher> TemplateMolecule::s_failedMatchCache;
bool TemplateMolecule::s_skipConnectedTo = false;
vector<Molecule *> *TemplateMolecule::s_componentClaimedMols = nullptr;
const int TemplateMolecule::MAX_DISJOINT_ITER;

bool TemplateMolecule::s_enumerating = false;
vector <int> TemplateMolecule::s_choice;
vector <int> TemplateMolecule::s_nChoices;
vector < vector <int> > TemplateMolecule::s_matchingCandidates;
unsigned int TemplateMolecule::s_nextDecision = 0;
bool TemplateMolecule::s_choiceFailed = false;


/*! Only constructor for TemplateMolecules */
TemplateMolecule::TemplateMolecule(MoleculeType * moleculeType){
	this->moleculeType=moleculeType;
	this->uniqueTemplateID=TotalTemplateMoleculeCount++;

	this->n_mapGenerators=0;
	this->mapGenerators=new MapGenerator*[0];

	//Start everything off with no constraints, then we will reinitialize
	//every time we add some type of constraint
	this->emptyComps=new int[0];
	this->occupiedComps=new int[0];
	this->compStateConstraint_Comp=new int[0];
	this->compStateConstraint_Constraint=new int[0];
	this->compStateExclusion_Comp=new int[0];
	this->compStateExclusion_Exclusion=new int[0];
	this->bondComp=new int[0];
	this->bondCompName=new string[0];
	this->bondPartner=new TemplateMolecule * [0];
	this->bondPartnerCompName=new string[0];
	this->bondPartnerCompIndex=new int[0];
	this->hasVisitedBond=new bool[0];
	//
	this->n_emptyComps=0;
	this->n_occupiedComps=0;
	this->n_compStateConstraint=0;
	this->n_compStateExclusion=0;

	this->n_bonds=0;
	this->n_connectedTo=0;
	this->patternHasConnectedTo=-1;
	this->connectedTo=new TemplateMolecule*[n_connectedTo];
	this->hasTraversedDownConnectedTo=new bool[n_connectedTo];
	this->otherTemplateConnectedToIndex=new int[n_connectedTo];
	this->connectedToHasRxnCenter=new bool[n_connectedTo];



	//Init symmetric site matchers...
	this->n_symComps=0;
	this->symCompName=new string[0];
	this->symCompUniqueId=new string[0];
	this->symCompStateConstraint=new int[0];
	this->symCompBoundState=new int[0];  //either Empty (0) or Occupied (1);
	this->symBondPartner=new TemplateMolecule * [0];
	this->symBondPartnerCompName=new string[0];
	this->symBondPartnerCompIndex=new int[0];
	this->hasTraversedDownSym=new bool[0];


	//Get information from the moleculeType as to how we might
	//match up each of its components
	this->n_totalComps=moleculeType->getNumOfComponents();
	this->isSymCompMapped=new bool[n_totalComps];
	this->compIsAlwaysMapped=new bool[n_totalComps];
	for(int i=0; i<n_totalComps; i++) {
		isSymCompMapped[i]=false;
		compIsAlwaysMapped[i]=false;
	}

	//
	this->matchMolecule=0;
	this->hasVisitedThis=false;

	//finally, we have to register this template molecule with the molecule
	//type so that we can easily destroy them at the end.
	this->moleculeType->addTemplateMolecule(this);

	this->mappedTm = NULL;
	this->compartment = NULL;
	this->speciesCompartment = NULL;
}


TemplateMolecule::~TemplateMolecule() {

	for(int i=0; i<n_mapGenerators; i++) {
		delete mapGenerators[i];
		mapGenerators[i]=0;
	}
	delete [] mapGenerators;

	delete [] emptyComps;
	delete [] occupiedComps;
	delete [] compStateConstraint_Comp;
	delete [] compStateConstraint_Constraint;
	delete [] compStateExclusion_Comp;
	delete [] compStateExclusion_Exclusion;
	delete [] symCompUniqueId;

	delete [] bondComp;
	delete [] bondCompName;
	delete [] bondPartner;
	delete [] bondPartnerCompName;
	delete [] bondPartnerCompIndex;
	delete [] hasVisitedBond;

	delete [] connectedTo;
	delete [] hasTraversedDownConnectedTo;
	delete [] otherTemplateConnectedToIndex;
	delete [] connectedToHasRxnCenter;

	delete [] symCompName;
	delete [] symCompBoundState;
	delete [] symCompStateConstraint;
	delete [] symBondPartner;
	delete [] symBondPartnerCompName;
	delete [] symBondPartnerCompIndex;
	delete [] hasTraversedDownSym;

	delete [] isSymCompMapped;
	delete [] compIsAlwaysMapped;

	matchMolecule=0;
	hasVisitedThis=false;
}



string TemplateMolecule::getMoleculeTypeName() const {
	return moleculeType->getName();
}

string TemplateMolecule::getCompartmentId() const {
	return compartment ? compartment->getId() : "";
}


bool TemplateMolecule::hasChangeMapGenerator() const {
	for(int i=0; i<n_mapGenerators; i++) {
		if(!mapGenerators[i]->isTag() && !mapGenerators[i]->isContext()) return true;
	}
	return false;
}


bool TemplateMolecule::hasNonContextMapGenerator() const {
	for(int i=0; i<n_mapGenerators; i++) {
		if(!mapGenerators[i]->isContext()) return true;
	}
	return false;
}


void TemplateMolecule::findSymCompForks() {
	symCompMayFork.assign(n_symComps,false);
	for(int c=0; c<n_symComps; c++) {
		if(symBondPartner[c]==0) continue;

		// Go through the templates on the far side of this bond, without
		// coming back through this one.  A tag there counts too: it has to sit
		// on a molecule that the sites picked for the other components leave
		// free.  Matches that differ only in their tags are then merged.  A
		// molecule that the rule leaves as it is does not count: BioNetGen
		// makes one reaction whichever one it is.
		vector <TemplateMolecule *> seen(1,this);
		vector <TemplateMolecule *> toVisit(1,symBondPartner[c]);
		while(!toVisit.empty() && !symCompMayFork[c]) {
			TemplateMolecule *t = toVisit.back();
			toVisit.pop_back();
			if(find(seen.begin(),seen.end(),t)!=seen.end()) continue;
			seen.push_back(t);
			if(t->hasNonContextMapGenerator()) symCompMayFork[c]=true;
			for(int b=0; b<t->n_bonds; b++) toVisit.push_back(t->bondPartner[b]);
			for(int k=0; k<t->n_symComps; k++) {
				if(t->symBondPartner[k]!=0) toVisit.push_back(t->symBondPartner[k]);
			}
		}
	}
}


bool TemplateMolecule::mayFork() const {
	for(unsigned int c=0; c<symCompMayFork.size(); c++) {
		if(symCompMayFork[c]) return true;
	}
	return false;
}


void TemplateMolecule::addMapGenerator(MapGenerator *mg) {
	MapGenerator ** newMapGenerators = new MapGenerator*[n_mapGenerators+1];
	for(int i=0; i<n_mapGenerators; i++) {
		newMapGenerators[i]=mapGenerators[i];
	}
	newMapGenerators[n_mapGenerators]=mg;
	delete [] mapGenerators;
	mapGenerators = newMapGenerators;
	n_mapGenerators++;
}












void TemplateMolecule::addEmptyComponent(const string& cName) {
	if(moleculeType->isEquivalentComponent(cName)) {
		printErrorAndExit("Cannot add empty binding site of a symmetric component with addEmptyComponent() function.");
	}
	int compIndex=moleculeType->getCompIndexFromName(cName);
	int *newEmptyCompArray=new int[n_emptyComps+1];
	for(int i=0; i<n_emptyComps; i++)
		newEmptyCompArray[i]=this->emptyComps[i];
	newEmptyCompArray[n_emptyComps]=compIndex;
	delete [] emptyComps;
	emptyComps=newEmptyCompArray;
	n_emptyComps++;
	compIsAlwaysMapped[compIndex]=true;
}
void TemplateMolecule::addBoundComponent(const string& cName) {
	if(moleculeType->isEquivalentComponent(cName)) {
		printErrorAndExit("Cannot add bound binding site of a symmetric component with addBoundComponent() function.");
	}
	int compIndex=moleculeType->getCompIndexFromName(cName);
	int *newOccupiedCompArray=new int[n_occupiedComps+1];
	for(int i=0; i<n_occupiedComps; i++)
		newOccupiedCompArray[i]=this->occupiedComps[i];
	newOccupiedCompArray[n_occupiedComps]=compIndex;
	delete [] occupiedComps;
	occupiedComps=newOccupiedCompArray;
	n_occupiedComps++;
	compIsAlwaysMapped[compIndex]=true;
}
void TemplateMolecule::addComponentConstraint(const string& cName, const string& stateName) {
	if(moleculeType->isEquivalentComponent(cName)) {
		printErrorAndExit("Cannot add component constraint of a symmetric component with addComponentConstraint() function.");
	}
	int compIndex=moleculeType->getCompIndexFromName(cName);
	int stateValue=moleculeType->getStateValueFromName(compIndex,stateName);
	addComponentConstraint(cName,stateValue);

}
void TemplateMolecule::addComponentConstraint(const string& cName, int stateValue) {
	if(moleculeType->isEquivalentComponent(cName)) {
		printErrorAndExit("Cannot add component constraint of a symmetric component with addComponentConstraint() function.");
	}
	int compIndex=moleculeType->getCompIndexFromName(cName);

	for(int i=0; i<n_compStateConstraint; i++) {
		if(compStateConstraint_Comp[i]==compIndex) {
			if(compStateConstraint_Constraint[i]!=stateValue) {
				throw std::runtime_error("Cannot add mutually exclusive constraints to the same component!");
			}
			return; // already has this exact constraint
		}
	}

	int *newConstraint_Comp=new int[n_compStateConstraint+1];
	int *newConstraint_Constraint=new int[n_compStateConstraint+1];
	for(int i=0; i<n_compStateConstraint; i++) {
		newConstraint_Comp[i]=compStateConstraint_Comp[i];
		newConstraint_Constraint[i]=compStateConstraint_Constraint[i];
	}
	newConstraint_Comp[n_compStateConstraint]=compIndex;
	newConstraint_Constraint[n_compStateConstraint]=stateValue;
	delete [] compStateConstraint_Comp;
	delete [] compStateConstraint_Constraint;
	compStateConstraint_Comp=newConstraint_Comp;
	compStateConstraint_Constraint=newConstraint_Constraint;
	n_compStateConstraint++;
	compIsAlwaysMapped[compIndex]=true;
}
void TemplateMolecule::addComponentExclusion(const string& cName, const string& stateName) {
	if(moleculeType->isEquivalentComponent(cName)) {
		printErrorAndExit("Cannot add component exclusion of a symmetric component with addComponentExclusion() function.");
	}
	int compIndex=moleculeType->getCompIndexFromName(cName);
	int stateValue=moleculeType->getStateValueFromName(compIndex,stateName);
	addComponentExclusion(cName,stateValue);
}
void TemplateMolecule::addComponentExclusion(const string& cName, int stateValue) {
	if(moleculeType->isEquivalentComponent(cName)) {
		printErrorAndExit("Cannot add component exclusion of a symmetric component with addComponentExclusion() function.");
	}
	int compIndex=moleculeType->getCompIndexFromName(cName);

	int *newExclusion_Comp=new int[n_compStateExclusion+1];
	int *newExclusion_Exclusion=new int[n_compStateExclusion+1];
	for(int i=0; i<n_compStateExclusion; i++) {
		newExclusion_Comp[i]=compStateExclusion_Comp[i];
		newExclusion_Exclusion[i]=compStateExclusion_Exclusion[i];
	}
	newExclusion_Comp[n_compStateExclusion]=compIndex;
	newExclusion_Exclusion[n_compStateExclusion]=stateValue;
	delete [] compStateExclusion_Comp;
	delete [] compStateExclusion_Exclusion;
	compStateExclusion_Comp=newExclusion_Comp;
	compStateExclusion_Exclusion=newExclusion_Exclusion;
	n_compStateExclusion++;
	compIsAlwaysMapped[compIndex]=true;
}

void TemplateMolecule::addBondExclusion(
		const string& cName, MoleculeType *partnerType,
		const string& partnerCompName,
		const vector<pair<string, string> >& partnerStates,
		Compartment *partnerCompartment) {
	if(moleculeType->isEquivalentComponent(cName)) {
		printErrorAndExit("Cannot add bond exclusion of a symmetric component with addBondExclusion() function.");
	}
	BondExclusion excl;
	excl.compIndex = moleculeType->getCompIndexFromName(cName);
	excl.partnerType = partnerType;
	excl.partnerCompIndex = -1;
	excl.partnerEqClass = -1;
	excl.partnerCompartment = partnerCompartment;
	if (partnerType != 0 && !partnerCompName.empty()) {
		if (partnerType->isEquivalentComponent(partnerCompName)) {
			excl.partnerEqClass = partnerType->getEquivalencyClassNumber(partnerCompName);
		} else {
			excl.partnerCompIndex = partnerType->getCompIndexFromName(partnerCompName);
		}
	}
	if (partnerType != 0) {
		for (size_t i = 0; i < partnerStates.size(); ++i) {
			if (partnerType->isEquivalentComponent(partnerStates[i].first)) {
				printErrorAndExit("Cannot add bond exclusion with symmetric partner component state in addBondExclusion() function.");
			}
			int pCompIdx = partnerType->getCompIndexFromName(partnerStates[i].first);
			int pStateVal = partnerType->getStateValueFromName(pCompIdx, partnerStates[i].second);
			excl.partnerStates.push_back(make_pair(pCompIdx, pStateVal));
		}
	}
	bondExclusions.push_back(excl);
	compIsAlwaysMapped[excl.compIndex] = true;
}

bool TemplateMolecule::matchesBondExclusions(Molecule *m) const {
	for (size_t i = 0; i < bondExclusions.size(); ++i) {
		const BondExclusion &excl = bondExclusions[i];
		if (!m->isBindingSiteBonded(excl.compIndex)) continue;
		Molecule *partner = m->getBondedMolecule(excl.compIndex);
		if (partner == 0) continue;
		if (excl.partnerType != 0 && partner->getMoleculeType() != excl.partnerType) continue;
		if (excl.partnerCompartment != 0 && partner->getCompartment() != excl.partnerCompartment) continue;
		int bondedSiteIdx = m->getBondedMoleculeBindingSiteIndex(excl.compIndex);
		if (excl.partnerCompIndex >= 0 && bondedSiteIdx != excl.partnerCompIndex) continue;
		if (excl.partnerEqClass >= 0) {
			if (!partner->getMoleculeType()->isEquivalentComponent(bondedSiteIdx) ||
					partner->getMoleculeType()->getEquivalenceClassNumber(bondedSiteIdx) != excl.partnerEqClass)
				continue;
		}
		bool allStatesMatch = true;
		for (size_t j = 0; j < excl.partnerStates.size(); ++j) {
			if (partner->getComponentState(excl.partnerStates[j].first) != excl.partnerStates[j].second) {
				allStatesMatch = false;
				break;
			}
		}
		if (allStatesMatch) return false;
	}
	return true;
}

void TemplateMolecule::clearConnectedTo()
{
	delete [] connectedTo;
	delete [] hasTraversedDownConnectedTo;
	delete [] otherTemplateConnectedToIndex;
	delete [] connectedToHasRxnCenter;
	this->n_connectedTo=0;
	this->patternHasConnectedTo=-1;
	this->patternComponents.clear();
	this->patternClaimedScratch.clear();
	this->connectedTo=new TemplateMolecule*[n_connectedTo];
	this->hasTraversedDownConnectedTo=new bool[n_connectedTo];
	this->otherTemplateConnectedToIndex=new int[n_connectedTo];
	this->connectedToHasRxnCenter=new bool[n_connectedTo];
}

void TemplateMolecule::addConnectedTo(TemplateMolecule *t2, int otherConToIndex) {
	addConnectedTo(t2,otherConToIndex,false);
}
void TemplateMolecule::addConnectedTo(TemplateMolecule *t2, int otherConToIndex,bool otherHasRxnCenter) {

	TemplateMolecule **newConnectedTo = new TemplateMolecule * [n_connectedTo+1];
	bool * newHasTraversedDownConnectedTo = new bool[n_connectedTo+1];
	int * newOtherTemplateConnectedToIndex = new int[n_connectedTo+1];
	bool *newConnectedToHasRxnCenter = new bool[n_connectedTo+1];
	for(int i=0; i<n_connectedTo; i++) {
		newConnectedTo[i]=connectedTo[i];
		newHasTraversedDownConnectedTo[i] = false;
		newOtherTemplateConnectedToIndex[i]=otherTemplateConnectedToIndex[i];
		newConnectedToHasRxnCenter[i]=connectedToHasRxnCenter[i];
	}
	newConnectedTo[n_connectedTo]=t2;
	newHasTraversedDownConnectedTo[n_connectedTo]=false;
	newOtherTemplateConnectedToIndex[n_connectedTo] = otherConToIndex;
	newConnectedToHasRxnCenter[n_connectedTo] = otherHasRxnCenter;
	delete [] connectedTo;
	delete [] hasTraversedDownConnectedTo;
	delete [] otherTemplateConnectedToIndex;
	delete [] connectedToHasRxnCenter;
	connectedTo=newConnectedTo;
	hasTraversedDownConnectedTo=newHasTraversedDownConnectedTo;
	otherTemplateConnectedToIndex=newOtherTemplateConnectedToIndex;
	connectedToHasRxnCenter = newConnectedToHasRxnCenter;
	n_connectedTo++;
}



void TemplateMolecule::printErrorAndExit(string message) {
	cerr<<"Error in TemplateMolecule!"<<endl;
	cerr<<message<<endl;
	cerr<<"\n In TemplateMolecule of type: "<< moleculeType->getName()<<endl;
	exit(4);
}


void TemplateMolecule::printDetails() {
	printDetails(cout);
}

void TemplateMolecule::printDetails(ostream &o) {
	o<<"-----------------------------\n";
	o<<"TemplateMolecule of type:   "<< moleculeType->getName();
	o<<", with id: "<<this->uniqueTemplateID;

	o<<"\n  Connected-to:                       ";
	if(n_connectedTo==0)o<<"none";
	for(int i=0;i<n_connectedTo; i++) {
		o<<"["<<connectedTo[i]->getMoleculeTypeName()<<"("<<connectedTo[i]->uniqueTemplateID<<")";
	    o<<",other index:"<<otherTemplateConnectedToIndex[i];
	    o<<","<<this->connectedToHasRxnCenter[i]<<"]   ";
	}

	o<<"\n  Empty Binding Site Constraints:      ";
	if(n_emptyComps==0)o<<"none";
	for(int i=0;i<n_emptyComps; i++)
		o<<moleculeType->getComponentName(emptyComps[i])<<"(index="<<emptyComps[i]<<")  ";

	o<<"\n  Occupied Binding Site Constraints:   ";
	if(n_occupiedComps==0)o<<"none";
	for(int i=0;i<n_occupiedComps; i++)
		o<<moleculeType->getComponentName(occupiedComps[i])<<"(index="<<occupiedComps[i]<<")  ";

	o<<"\n  State Value Constraints:             ";
	if(n_compStateConstraint==0)o<<"none";
	for(int i=0;i<n_compStateConstraint; i++) {
		o<<moleculeType->getComponentName(compStateConstraint_Comp[i])<<"(index="<<compStateConstraint_Comp[i]<<")=";
		o<<moleculeType->getComponentStateName(compStateConstraint_Comp[i],compStateConstraint_Constraint[i])<<" ";
	}

	o<<"\n  State Value Exclusions:              ";
	if(n_compStateExclusion==0)o<<"none";
	for(int i=0;i<n_compStateExclusion; i++) {
		o<<moleculeType->getComponentName(compStateExclusion_Comp[i])<<"(index="<<compStateExclusion_Exclusion[i]<<")=";
		o<<moleculeType->getComponentStateName(compStateExclusion_Comp[i],compStateExclusion_Exclusion[i])<<" ";
	}

	o<<"\n  Bond Constraints:                    ";
	if(n_bonds==0)o<<"none";
	for(int i=0;i<n_bonds; i++) {
		o<<moleculeType->getComponentName(bondComp[i])<<"(index="<<bondComp[i]<<"):";
		o<<bondPartner[i]->getMoleculeTypeName()<<"("<<bondPartnerCompName[i]<<")";
	}

	o<<"\n  Symmetric Constraints:               ";
	if(n_symComps==0)o<<"none";
	for(int i=0;i<n_symComps; i++) {

		o<<symCompName[i];
		if(symCompStateConstraint[i]>=0) {
			o<<"~"<<symCompStateConstraint[i];
		}
		if(symCompBoundState[i]==EMPTY) {
			o<<",notBonded";
		} else if (this->symCompBoundState[i]==OCCUPIED) {
			if(symBondPartner[i]==0) {
				o<<"!+";
			} else {
				o<<"!"<<symBondPartner[i]->getMoleculeTypeName();
				o<<"("<<symBondPartnerCompName[i]<<")";

			}
		} else if (symCompBoundState[i]==NO_CONSTRAINT) {
			o<<"!?";
		}
		o<<"  ";
	}

	o<<"\n  Map Generators:                      ";
	o<<n_mapGenerators<<" generators.";

	o<<"\n  Pattern:                             ";
	o<<this->getPatternString();

	o<<"\n  Transformed Pattern:                 ";
	if (mappedTm != NULL) {
		o<<mappedTm->getPatternString();
	} else {
		o<<"none";
	}
	o<<endl;
	o<<endl;

}


void TemplateMolecule::addSymCompConstraint(string cName, string uniqueId,
		int bondState,int stateConstraint)
{
	if(!moleculeType->isEquivalentComponent(cName)) {
		printErrorAndExit("Cannot add a symmetric component constraint on a component that is not symmetric!");
	}

	//Error checking on bond state!!!

	//Same idea as before, we just have to do some more work for
	//symmetric constraints...  so first create some temporary arrays
	string *newSymCompName = new string[n_symComps+1];
	string *newSymCompUniqueId = new string[n_symComps+1];
	int *newSymCompStateConstraint = new int[n_symComps+1];
	int *newSymBoundState = new int[n_symComps+1];
	TemplateMolecule **newSymBondPartner = new TemplateMolecule *[n_symComps+1];
	string *newSymBondPartnerCompName = new string[n_symComps+1];
	int *newSymBondPartnerCompIndex = new int[n_symComps+1];
	bool *newHasTraversedDownSym = new bool[n_symComps+1];

	//copy over the old information
	for(int k=0; k<n_symComps; k++) {
		newSymCompName[k] = symCompName[k];
		newSymCompUniqueId[k] = symCompUniqueId[k];
		newSymCompStateConstraint[k] = symCompStateConstraint[k];
		newSymBoundState[k] = symCompBoundState[k];
		newSymBondPartner[k] = symBondPartner[k];
		newSymBondPartnerCompName[k] = symBondPartnerCompName[k];
		newSymBondPartnerCompIndex[k] = symBondPartnerCompIndex[k];
		newHasTraversedDownSym[k]=hasTraversedDownSym[k];
	}

	//store the new information
	newSymCompName[n_symComps] = cName;
	newSymCompUniqueId[n_symComps] = uniqueId;
	newSymCompStateConstraint[n_symComps] = stateConstraint;
	newSymBoundState[n_symComps] = bondState;
	newSymBondPartner[n_symComps] = 0;
	newSymBondPartnerCompName[n_symComps] = "";
	newSymBondPartnerCompIndex[n_symComps] = -1;
	newHasTraversedDownSym[n_symComps]=false;


	//delete the duplicated information
	delete [] symCompName;
	delete [] symCompUniqueId;
	delete [] symCompStateConstraint;
	delete [] symCompBoundState;
	delete [] symBondPartner;
	delete [] symBondPartnerCompName;
	delete [] symBondPartnerCompIndex;
	delete [] hasTraversedDownSym;

	//transfer over the information
	symCompName = newSymCompName;
	symCompUniqueId = newSymCompUniqueId;
	symCompStateConstraint = newSymCompStateConstraint;
	symCompBoundState = newSymBoundState;
	symBondPartner = newSymBondPartner;
	symBondPartnerCompName = newSymBondPartnerCompName;
	symBondPartnerCompIndex = newSymBondPartnerCompIndex;
	hasTraversedDownSym = newHasTraversedDownSym;

	n_symComps++;
	vector <int> canBeMappedToVector;
	canBeMappedTo.push_back(canBeMappedToVector);
}

void TemplateMolecule::addSymBond(string thisBsiteName, string thisCompId,
		TemplateMolecule *t2, string bSiteName2)
{
	//find thisCompId in our set of symmetric sites, and make changes
	//to it.  We have to register this symmetric site before we can make
	//a bond to it...
	for(int i=0; i<n_symComps; i++) {
		if(symCompUniqueId[i].compare(thisCompId)==0) {
			if(symBondPartner[i]!=0) {
				printErrorAndExit("Trying to bind a symmetric site that is already bound!");
			}
			symBondPartner[i]=t2;
			symBondPartnerCompName[i]=bSiteName2;
			if(t2->moleculeType->isEquivalentComponent(bSiteName2)) {
				symBondPartnerCompIndex[i]=-1;
			} else {
				symBondPartnerCompIndex[i]=t2->moleculeType->getCompIndexFromName(bSiteName2);
			}
			symCompBoundState[i]=OCCUPIED;
			return;
		}
	}

	//If we got here, then we couldn't find the compId in our symmetric
	//component constraints, so we must abort.
	string error="Cannot add a bond to a symmetric component if that component has not\n";
	error+="been registered yet! (meaning there is no matching uniqueComponentId.";
	printErrorAndExit(error);

}


void TemplateMolecule::addBond(string thisBsiteName,
		TemplateMolecule *t2, string bSiteName2)
{
	//If we called this, then we are adding a bond to a nonsymmetric site

	//First, initialize the new arrays
	int *newBondComp = new int[n_bonds+1];
	string *newBondCompName = new string[n_bonds+1];
	TemplateMolecule **newBondPartner = new TemplateMolecule *[n_bonds+1];
	string *newBondPartnerCompName = new string[n_bonds+1];
	int *newBondPartnerCompIndex = new int[n_bonds+1];
	bool *newHasVisitedBond = new bool[n_bonds+1];

	int compIndex=moleculeType->getCompIndexFromName(thisBsiteName);

	//Copy over original the information to the new arrays
	for(int k=0; k<n_bonds; k++) {
		newBondComp[k] = bondComp[k];
		newBondCompName[k] = bondCompName[k];
		newBondPartner[k] = bondPartner[k];
		newBondPartnerCompName[k] = bondPartnerCompName[k];
		newBondPartnerCompIndex[k] = bondPartnerCompIndex[k];
		newHasVisitedBond[k] = false; //this should always be false here!
	}

	//Insert the new information
	newBondComp[n_bonds] = compIndex;
	newBondCompName[n_bonds] = thisBsiteName;
	newBondPartner[n_bonds] = t2;
	newBondPartnerCompName[n_bonds] = bSiteName2;
	if(t2->moleculeType->isEquivalentComponent(bSiteName2)) {
		newBondPartnerCompIndex[n_bonds] = -1;
	} else {
		newBondPartnerCompIndex[n_bonds]=t2->moleculeType->getCompIndexFromName(bSiteName2);
	}
	newHasVisitedBond[n_bonds] = false;

	//Delete the duplicated information
	delete [] bondComp;
	delete [] bondCompName;
	delete [] bondPartner;
	delete [] bondPartnerCompName;
	delete [] bondPartnerCompIndex;
	delete [] hasVisitedBond;

	//Reassign the new information
	bondComp = newBondComp;
	bondCompName = newBondCompName;
	bondPartner=newBondPartner;
	bondPartnerCompName=newBondPartnerCompName;
	bondPartnerCompIndex=newBondPartnerCompIndex;
	hasVisitedBond=newHasVisitedBond;
	n_bonds++;
	compIsAlwaysMapped[compIndex]=true;
}




void TemplateMolecule::bind(TemplateMolecule *t1, string bSiteName1, string compId1,
				TemplateMolecule *t2, string bSiteName2, string compId2)
{
	if(t1->moleculeType->isEquivalentComponent(bSiteName1)) {
		t1->addSymBond(bSiteName1, compId1, t2, bSiteName2);
	} else {
		t1->addBond(bSiteName1, t2, bSiteName2);
	}

	if(t2->moleculeType->isEquivalentComponent(bSiteName2)) {
		t2->addSymBond(bSiteName2, compId2, t1, bSiteName1);
	} else {
		t2->addBond(bSiteName2, t1, bSiteName1);
	}
}


bool TemplateMolecule::contains(TemplateMolecule *tempMol)
{
	bool found = false;
	//the queues and lists should be static for efficiency
	//queue Q, depth queue D, and list T
	//queue <TemplateMolecule *> q;
	list <TemplateMolecule *> t;
	//queue <int> d;

	int currentDepth = 0;

	//First add this molecule
	q.push(this);
	t.push_back(this);
	d.push(currentDepth+1);
	this->hasVisitedThis=true;

	//Look at children until the queue is empty
	while(!q.empty())
	{
		//Get the next parent to look at (currentMolecule)
		TemplateMolecule *cTM = q.front();
		currentDepth = d.front();
		q.pop();
		d.pop();

		//Check if we found the molecule
		if(cTM==tempMol) {
			found=true;
			break;
		}

		//Loop through the bonds for the non-symmetric case
		for(int b=0; b<cTM->n_bonds; b++) {

			//If we are connected through this bond, retrieve the connection
			if(cTM->bondPartner[b]!=0) {
				TemplateMolecule *neighbor = cTM->bondPartner[b];
				if(!neighbor->hasVisitedThis) {
					neighbor->hasVisitedThis=true;
					t.push_back(neighbor);
					q.push(neighbor);
					d.push(currentDepth+1);
		}	}	}

		//Loop through the bonds for the symmetric sites, because
		//we should add those as well
		for(int b=0; b<cTM->n_symComps;b++) {
			if(cTM->symBondPartner[b]!=0) {
				TemplateMolecule *neighbor = cTM->symBondPartner[b];
				if(!neighbor->hasVisitedThis) {
					neighbor->hasVisitedThis=true;
					t.push_back(neighbor);
					q.push(neighbor);
					d.push(currentDepth+1);
		}	}	}

		//Finally, also loop through the "connected-to" molecules
		for(int b=0; b<cTM->n_connectedTo;b++) {
			if(cTM->connectedTo[b]!=0) {
				TemplateMolecule *neighbor = cTM->connectedTo[b];
				if(!neighbor->hasVisitedThis) {
					neighbor->hasVisitedThis=true;
					t.push_back(neighbor);
					q.push(neighbor);
					d.push(currentDepth+1);
		}	}	}
	}

	//clear the hasVisitedMolecule values
	for( tmIter = t.begin(); tmIter != t.end(); tmIter++ )
		(*tmIter)->hasVisitedThis=false;

	//the queues should be empty, but we should clear the list of
	//Template molecules that we have aggregated.
	t.clear();
	while(!q.empty()) q.pop();
	while(!d.empty()) d.pop();

	return found;
}


void TemplateMolecule::traverse(TemplateMolecule *tempMol, vector <TemplateMolecule *> &tmList, bool skipConnectedTo)
{
	//the queues and lists should be static for efficiency
	//queue Q, depth queue D
	//queue <TemplateMolecule *> q;
	//queue <int> d;
	int currentDepth = 0;

	q.push(tempMol);
	tmList.push_back(tempMol);
	d.push(currentDepth+1);
	tempMol->hasVisitedThis=true;

	//Look at children until the queue is empty
	while(!q.empty())
	{
		//Get the next parent to look at (currentMolecule)
		TemplateMolecule *cTM = q.front();
		currentDepth = d.front();
		q.pop();
		d.pop();

		//Loop through the bonds for the non-symmetric case
		for(int b=0; b<cTM->n_bonds; b++) {

		//If we are connected through this bond, retrieve the connection
		if(cTM->bondPartner[b]!=0) {
			TemplateMolecule *neighbor = cTM->bondPartner[b];
			if(!neighbor->hasVisitedThis) {
				neighbor->hasVisitedThis=true;
				tmList.push_back(neighbor);
				q.push(neighbor);
				d.push(currentDepth+1);
		}	}	}

		//Loop through the bonds for the symmetric sites, because
		//we should add those as well
		for(int b=0; b<cTM->n_symComps;b++) {
			if(cTM->symBondPartner[b]!=0) {
				TemplateMolecule *neighbor = cTM->symBondPartner[b];
				if(!neighbor->hasVisitedThis) {
					neighbor->hasVisitedThis=true;
					tmList.push_back(neighbor);
					q.push(neighbor);
					d.push(currentDepth+1);
		}	}	}

		if(!skipConnectedTo) {
			//Finally, also loop through the "connected-to" molecules
			for(int b=0; b<cTM->n_connectedTo;b++) {
				if(cTM->connectedTo[b]!=0) {
					TemplateMolecule *neighbor = cTM->connectedTo[b];
					if(!neighbor->hasVisitedThis) {
						neighbor->hasVisitedThis=true;
						tmList.push_back(neighbor);
						q.push(neighbor);
						d.push(currentDepth+1);
			}	}	}
		}
	}

	//clear the has visitedMolecule values
	for( tmVecIter = tmList.begin(); tmVecIter != tmList.end(); tmVecIter++ ) {
		(*tmVecIter)->hasVisitedThis=false;
	}

	while(!q.empty()) q.pop();
	while(!d.empty()) d.pop();
}



void TemplateMolecule::clear() {
	if(matchMolecule!=0) {
		matchMolecule->isMatchedTo=0;
		matchMolecule=0;
	}
	for(int b=0; b<n_bonds; b++) hasVisitedBond[b]=false;

	if(n_symComps>0) {
		for(int c=0; c<n_symComps; c++) {
			canBeMappedTo.at(c).clear();
		}
	}

	for(int t=0; t<n_connectedTo; t++) {
		hasTraversedDownConnectedTo[t]=false;
	}

}


//Need this to properly process connected-to patterns!
//same as clear, except it does not clear the molecules.  You
//will have to do that manually!
void TemplateMolecule::clearTemplateOnly() {
	if(matchMolecule!=0) {
		matchMolecule=0;
	}
	for(int b=0; b<n_bonds; b++) hasVisitedBond[b]=false;

	if(n_symComps>0) {
		for(int c=0; c<n_symComps; c++) {
			canBeMappedTo.at(c).clear();
		}
	}

	for(int t=0; t<n_connectedTo; t++) {
		hasTraversedDownConnectedTo[t]=false;
	}
}



bool TemplateMolecule::compare(Molecule *m)
{
	// I think we need a 4th argument?  To be safe. --Justin
	// answer:  we don't have to because the 4th arg of compare() has a default
	//          value of false, see the header file declaration.  Although we
	//          still might want to add it here just so that we're clear.  --michael
	return compare(m,0,0);
	// like this:
	//return compare(m,0,0,false);
}

int TemplateMolecule::countMatches(Molecule *m, const list<Molecule *> *knownComplexMembers)
{
	if (m == nullptr || !m->isAlive() || m->getMoleculeType() != this->moleculeType) {
		return 0;
	}

	// Fast path: single-molecule template with no connectedTo or bonds.
	if (this->n_connectedTo == 0 && this->n_bonds == 0 && this->n_symComps == 0) {
		return compare(m) ? 1 : 0;
	}

	// bngsim: how to count the pattern does not change once it is built, so
	// it is worked out on the first call: compare() for a pattern without "."
	// or with one bonded component, otherwise an embedding of each bonded
	// component in turn.  Walking the pattern and splitting it into components
	// on every call allocated on every molecule an observable counts: a local
	// function that reads such an observable on a large complex then took most
	// of a run, and an observable such as Rec.Rec a quarter of one.
	if (this->patternHasConnectedTo == 0) {
		return compare(m) ? 1 : 0;
	}
	if (this->patternHasConnectedTo < 0) {
		vector<TemplateMolecule *> allTms;
		TemplateMolecule::traverse(this, allTms, TemplateMolecule::FIND_ALL);
		bool anyConnectedTo = false;
		for (TemplateMolecule *tm : allTms) {
			if (tm != nullptr && tm->getN_connectedTo() > 0) {
				anyConnectedTo = true;
				break;
			}
		}
		patternComponents.clear();
		if (anyConnectedTo) {
			// Partition the pattern into its bonded components (ignoring connectedTo edges).
			std::unordered_set<TemplateMolecule *> visitedTms;
			auto addComponentFrom = [&](TemplateMolecule *seed) {
				vector<TemplateMolecule *> comp;
				TemplateMolecule::traverse(seed, comp, TemplateMolecule::SKIP_CONNECTED_TO);
				for (TemplateMolecule *tm : comp) visitedTms.insert(tm);
				patternComponents.push_back(std::move(comp));
			};
			addComponentFrom(this);
			for (TemplateMolecule *tm : allTms) {
				if (tm == nullptr || visitedTms.count(tm) != 0) continue;
				addComponentFrom(tm);
			}
		}
		if (patternComponents.size() <= 1) {
			patternComponents.clear();
			this->patternHasConnectedTo = 0;
			return compare(m) ? 1 : 0;
		}
		patternClaimedScratch.assign(patternComponents.size(), vector<Molecule *>());
		this->patternHasConnectedTo = 1;
	}

	struct SkipConnectedToGuard {
		bool prevSkip;
		vector<Molecule *> *prevClaimed;
		SkipConnectedToGuard()
			: prevSkip(TemplateMolecule::s_skipConnectedTo),
			  prevClaimed(TemplateMolecule::s_componentClaimedMols) {
			TemplateMolecule::s_skipConnectedTo = true;
		}
		~SkipConnectedToGuard() {
			TemplateMolecule::s_skipConnectedTo = prevSkip;
			TemplateMolecule::s_componentClaimedMols = prevClaimed;
		}
	} guard;

	vector<Molecule *> &claimed0 = patternClaimedScratch[0];
	if (!matchPatternComponent(patternComponents[0], m, claimed0)) {
		return 0;
	}

	list<Molecule *> localComplexMols;
	const list<Molecule *> *complexMolsPtr = knownComplexMembers;
	if (complexMolsPtr == nullptr) {
		System *sys = m->getMoleculeType()->getSystem();
		if (sys != nullptr && sys->isUsingComplex() && m->getComplex() != nullptr) {
			complexMolsPtr = &(m->getComplex()->complexMembers);
		} else {
			m->traverseBondedNeighborhood(localComplexMols, ReactionClass::NO_LIMIT);
			complexMolsPtr = &localComplexMols;
		}
	}

	int totalEmbeddings = countComponentEmbeddings(1, *complexMolsPtr);

	for (Molecule *cm : claimed0) cm->isMatchedTo = 0;
	return totalEmbeddings;
}

bool TemplateMolecule::matchPatternComponent(const vector<TemplateMolecule *> &comp,
		Molecule *startMol, vector<Molecule *> &claimed)
{
	claimed.clear();
	if (startMol == nullptr || !startMol->isAlive() || startMol->isMatchedTo != 0) {
		return false;
	}
	TemplateMolecule::s_componentClaimedMols = &claimed;
	bool ok = comp[0]->compareImpl(startMol, 0, 0, true, 0);
	TemplateMolecule::s_componentClaimedMols = nullptr;
	if (!ok) {
		for (Molecule *cm : claimed) cm->isMatchedTo = 0;
		for (TemplateMolecule *tm : comp) tm->clearTemplateOnly();
		claimed.clear();
		return false;
	}
	return true;
}

int TemplateMolecule::countComponentEmbeddings(size_t compIdx, const list<Molecule *> &mols)
{
	if (compIdx == patternComponents.size()) {
		return 1;
	}
	const vector<TemplateMolecule *> &comp = patternComponents[compIdx];
	MoleculeType *targetType = comp[0]->getMoleculeType();
	vector<Molecule *> &claimed = patternClaimedScratch[compIdx];
	int total = 0;
	for (Molecule *cand : mols) {
		if (cand == nullptr || !cand->isAlive() || cand->isMatchedTo != 0) continue;
		if (cand->getMoleculeType() != targetType) continue;
		if (!matchPatternComponent(comp, cand, claimed)) continue;
		total += countComponentEmbeddings(compIdx + 1, mols);
		for (Molecule *cm : claimed) cm->isMatchedTo = 0;
	}
	return total;
}




bool TemplateMolecule::tryToMap(Molecule *toMap, string toMapComponent,
		Molecule *mappedFrom, string mappedFromComponent)
{
	bool canMapToSomething=false;
	for(int c=0; c<n_symComps; c++)
	{
		if(symCompName[c].compare(toMapComponent)!=0) continue;

		int *molEqComp; int n_molEqComp=0;
		moleculeType->getEquivalencyClass(molEqComp,n_molEqComp,this->symCompName[c]);
		for(int sc=0; sc<n_molEqComp; sc++)
		{
			//first make sure that we can map to this component
			if(compIsAlwaysMapped[molEqComp[sc]]) continue;

			//Now check each constraint to see if things are bound correctly
			if(this->symCompBoundState[c]==TemplateMolecule::EMPTY) {
				if(!toMap->isBindingSiteOpen(molEqComp[sc])) continue;
			} else if (symCompBoundState[c]==TemplateMolecule::OCCUPIED) {
				if(!toMap->isBindingSiteBonded(molEqComp[sc])) continue;
			}


			//make sure the states match up
			if(symCompStateConstraint[c]!=TemplateMolecule::NO_CONSTRAINT) {
				if(toMap->getComponentState(molEqComp[sc])!=this->symCompStateConstraint[c]) {
					continue;
				}
			}


			if(symBondPartner[c]!=0) {
				Molecule *m2=toMap->getBondedMolecule(molEqComp[sc]);
				if(m2!=0) {
					if(m2!=mappedFrom) {
						continue;
					}
				} else { continue; }
			} else {
				continue;
			}

			canMapToSomething=true;

			bool alreadyMappedHere = false;
			for(unsigned int cbm=0; cbm<canBeMappedTo.at(c).size(); cbm++) {
				if(canBeMappedTo.at(c).at(cbm)==molEqComp[sc]) alreadyMappedHere=true;
			}
			if(!alreadyMappedHere) canBeMappedTo.at(c).push_back(molEqComp[sc]);

		}


	}
	//If we couldn't map this symmetric component, then we must quit
	if(!canMapToSomething) {
		clear(); return false;
	}

	return true;
}

int TemplateMolecule::getNumDisjointSets(vector < TemplateMolecule * > &tMolecules,
				vector <vector <TemplateMolecule *> > &sets,
				vector <int> &uniqueSetId)
{
	int setCount=0;
	const unsigned int numMolecules = tMolecules.size();
	for(unsigned int i=0; i<numMolecules; i++)
	{
		//First see if this template was already found in a previous set.
		//if it was, then we don't have to traverse
		bool alreadyFound = false;
		for(unsigned int j=0; j<i; j++) {
			//search set J for this template
			const unsigned int setJSize = sets.at(j).size();
			for(unsigned int kj=0; kj<setJSize; kj++) {
				if(sets.at(j).at(kj)==tMolecules.at(i)) {
					alreadyFound = true;
					break;
				}
			}
			//If we found it, remember the uniqueSetId of set J
			if(alreadyFound) {
				uniqueSetId.push_back(uniqueSetId.at(j));
				vector <TemplateMolecule *> thisSet;
				sets.push_back(thisSet);
				break;
			}
		}
		if(alreadyFound) { continue; }
		else {
			//If we have not found this molecule before, then
			//it must be in a new set, so we traverse and remember that set

			uniqueSetId.push_back(setCount);
			setCount++;
			vector <TemplateMolecule *> thisSet;
			TemplateMolecule::traverse(tMolecules.at(i),thisSet,TemplateMolecule::SKIP_CONNECTED_TO);
			sets.push_back(thisSet);
		}
	}
	return setCount;
}

bool TemplateMolecule::isSymMapValid()
{
	//we have to find if a non overlapping set of mappings exists
	//for instance, if symComp1 and symComp2 can only be mapped to
	//the same site, then we do not have a match, because we have to
	//map both.

	//KEY ASSUMPTION!!  This appears to be true:
	// if c1 can be mapped to pos 0,1,2
	// and c2 can be mapped to pos 0, then c1 and c2
	// must be identical and therefore c2 must also map
	// to c1.
	// In other words, if we assume that c1 and c2 can only map to ALL the
	// same sites, or completely disjoint sets, then the method below
	// works (which I think is reasonable).  If not, then the method below
	// will miss certain permutations and we will get into trouble

	// Note!  update!  this assumption is not generally correct, and gets messed up
	// based on
	//Start at the current position equal to zero
	//int * curPos = new int[this->n_symComps];
	//curPos[0]=0;

//	int startComp=0; //Arbitrarily map the first component to its first possibility
//	int counter=0;
//	for(int curComp=startComp+1; curComp<n_symComps; curComp++)
//	{
//		//try to find a match for this current component
//		bool foundValidComp=false;
//		for(unsigned int i=0; i<canBeMappedTo.at(curComp).size(); i++) {
//			cout<<"trying to map :"<<curComp <<" to "<< i <<endl;
//			bool isOkPos=true;
//			for(int k=0; k<curComp;k++) {
//				if(canBeMappedTo.at(k).at(curPos[k]) == canBeMappedTo.at(curComp).at(i)) {
//					isOkPos=false; break;
//				}
//			}
//			if(isOkPos) {
//				curPos[curComp]=i;
//				cout<<"mapped :"<<curComp <<" to "<< i <<endl;
//				foundValidComp=true;
//				break;
//			}
//		}
//
//		//Debugging: this prints out the current mapping that is possible
////		for(int k=0; k<curComp; k++) {
////				if(k==0) cout<<"\t"<<counter<<": [";
////				else
////					cout<<"[";
////				cout<<canBeMappedTo.at(k).at(curPos[k])<<"]";
////		} cout<<endl;
//
//		if(!foundValidComp) {
//			//cout<<"nope.  sym map is not valid."<<endl;
//			return false;
//			//by the above assumption, if we cannot find a permutation that matches
//			//this site, then no valid permutation can exist ever! So quit immediately
//		}
//
//		//cout<<"this works so far: ";
//		//for(int k=0; k<curComp; k++) {
//		//		if(k==0) cout<<"\t"<<counter<<": [";
//		//		else cout<<"[";
//		//		cout<<canBeMappedTo.at(k).at(curPos[k])<<"]";
//		//} cout<<endl;
//
//		counter++;
//	}
//
//	//If we got here, then we matched every site succesfully, so we
//	//can generate a unique mapping.  This symMap is valid.
//	//cout<<"yes, it is valid."<<endl;
//	return true;



//  Here is code for a full traversal, which is usually fast, but can be
//  exceptionally long in certain circumstances, (for instance, if there are 6 identical
//  sites, then this will consider 6^6 permutations), which is why we make the above
//  assumption given in the beginning....
	//Loop until we've found a valid permutation, or have exhausted all possibilities
	//Start at the current position equal to zero
	int * curPos = new int[this->n_symComps];
	for(int i=0; i<n_symComps; i++) { curPos[i]=0; }


	int counter = 0;
	bool foundValid=false;
	bool lastCycle=false;
	while(!foundValid)
	{
		//Print current permutation (for debugging)
		//	if(k==0) cout<<"\t"<<counter<<": [";
		//	else cout<<"[";
		//	cout<<canBeMappedTo.at(k).at(curPos[k])<<"]";

		//Check if it is valid (note, might be more efficient to sort, then check
		//neighbors - but if there is only two or three unique sites, this will be
		//just as fast, because there is no overhead).
		bool isValid=true;
		for(int j=1;j<n_symComps; j++) {
			for(int k=0; k<j; k++) {
				if(canBeMappedTo.at(k).at(curPos[k]) == canBeMappedTo.at(j).at(curPos[j])) {
					isValid=false; break;
				}
			} if(!isValid) break;
		}

		//If it is valid, then we can just return true, because we are ok
		if(isValid) { delete [] curPos; return true; }

		counter++;

		//Cycle to the next permutation
		if(lastCycle) break;

		int curComponent = n_symComps-1;
		do {
			curPos[curComponent]++;
			if(curPos[curComponent]>=(int)canBeMappedTo.at(curComponent).size()) {
				curPos[curComponent] = 0;
				curComponent--;
			} else { break; }
			if(curComponent<0) {
				lastCycle = true; break;
			}
		} while(true);
	}
	delete [] curPos;
	return foundValid;
}




bool TemplateMolecule::checkBasicComponents(Molecule *m) {
	//Check all the basic components first to get them out of the way
	//First check that all of our states match
	for(int c=0; c<n_compStateConstraint; c++) {
		if(m->getComponentState(compStateConstraint_Comp[c]) != compStateConstraint_Constraint[c]) {
			return false;
		}
	}
	//Check that all of our exclusions are indeed not present (for state!=value checks)
	for(int c=0; c<n_compStateExclusion; c++) {
		if(m->getComponentState(compStateExclusion_Comp[c]) == compStateExclusion_Exclusion[c]) {
			return false;
		}
	}
	//Make sure binding sites that are open / occupied are
	for(int c=0; c<n_emptyComps; c++) {
		if(!m->isBindingSiteOpen(emptyComps[c])) {
			return false;
		}
	}
	for(int c=0; c<n_occupiedComps; c++) {
		if(!m->isBindingSiteBonded(occupiedComps[c])) {
			return false;
		}
	}
	if (!bondExclusions.empty() && !matchesBondExclusions(m)) {
		return false;
	}

	return true;
}

bool TemplateMolecule::checkBonds(Molecule *m, ReactantContainer *rc, MappingSet *ms, bool holdMolClearToEnd) {
	//Now for the tricky and fun part.  The actual traversal....
	//Cycle through the bonds

	

	for(int b=0; b<n_bonds; b++)
	{

		//continue on if we've been down this bond before
		if(hasVisitedBond[b]) { continue; }

		//The binding site must be occupied!
		if(m->isBindingSiteOpen(bondComp[b])) {
			return false;
		}

		//Grab the template molecule and the actual molecule that we have to compare
		TemplateMolecule *t2=bondPartner[b];
		Molecule *m2=m->getBondedMolecule(bondComp[b]);

		//If this template has been matched already, then it should be matched
		//to m2.  IF not, we have problems.  If it has already been matched, then continue.
		if(t2->matchMolecule!=0) {
			if(t2->matchMolecule!=m2) {
				return false;
			} else { continue; }
		}

		//Now we have to make sure that the correct bond is present on the other side
		//of the interaction. This can be tricky because of symmetric sites!
		//Every index below -- bondPartnerCompIndex[b] in the normal branch, and
		//the equivalency-class indices tryToMap() takes from t2's type in the
		//symmetric one -- is a component index in the PARTNER TEMPLATE's molecule
		//type, applied to m2. That only means anything if m2 is of that type, and
		//nothing has checked yet: the check is in t2->compare(m2,...), reached
		//after those reads. Molecule::bond and Molecule::indexOfBond are sized to
		//the molecule's own component count and the accessors do not bounds-check,
		//so a molecule of a shorter type is read out of bounds -- in tcr.bngl a
		//ZAP70 bound to a LAT (2 components) is read at LCP2's component index 3,
		//past the end of LAT's two-element bond array, which AddressSanitizer
		//reports as a heap-buffer-overflow here. Where the stray index lands
		//inside the array instead, it reads an unrelated component's bond.
		//A molecule of another type cannot satisfy a template of this one, so the
		//bond cannot match -- which is the verdict compare() reaches anyway. Answer
		//it before reading anything.
		if(m2->getMoleculeType()!=t2->getMoleculeType()) {
			return false;
		}

		if(bondPartnerCompIndex[b]<0) { //Argh!  this means we are symmetric!!


			//See if we can map this bond to one of the symmetric components on m2
			bool canMap = t2->tryToMap(m2,bondPartnerCompName[b],m,bondCompName[b]);
			if(canMap) {
				this->hasVisitedBond[b]=true;
				bool match = t2->compare(m2,rc,ms,holdMolClearToEnd);
				if(!match) {
					return false;
				}
			} else {
				return false;
			}

		} else { //Phew!  we can check this guy normally.

			//m2->printDetails();

			//First, make sure the opposite molecule is connected to this molecule correctly
			//and has not been matched before, and we are connected to the correct bond
			//on this molecule
			Molecule *potentialMatch=m2->getBondedMolecule(bondPartnerCompIndex[b]);
			int thisBond = m2->getBondedMoleculeBindingSiteIndex(bondPartnerCompIndex[b]);
			if(potentialMatch==nullptr) {
				return false;
			}
			if(potentialMatch!=matchMolecule) {
				return false;
			}
			if(thisBond!=bondComp[b]) {
				return false;
			}

			//Remember that we've visited this bond before, should we ever come back to it.
			this->hasVisitedBond[b]=true;

			//Now traverse onto this molecule, and make sure we match down the list
			bool match=t2->compare(m2,rc,ms,holdMolClearToEnd);
			if(!match) {
				return false;
			}
		}

	}



	return true;
}

bool TemplateMolecule::isSymBondCandidate(Molecule *m, int c, int site) {
	//The checks checkSymmetricComponents() makes on a site of m before comparing
	//the molecule bonded there to symBondPartner[c]
	if(compIsAlwaysMapped[site]) return false;
	if(symCompBoundState[c]==TemplateMolecule::EMPTY) {
		if(!m->isBindingSiteOpen(site)) return false;
	} else if(symCompBoundState[c]==TemplateMolecule::OCCUPIED) {
		if(!m->isBindingSiteBonded(site)) return false;
	}
	if(symCompStateConstraint[c]!=TemplateMolecule::NO_CONSTRAINT) {
		if(m->getComponentState(site)!=symCompStateConstraint[c]) return false;
	}
	Molecule *m2=m->getBondedMolecule(site);
	if(m2==0 || m2->getMoleculeType()!=symBondPartner[c]->getMoleculeType()) return false;
	if(symBondPartnerCompIndex[c]>=0) {
		if(m2->getBondedMolecule(symBondPartnerCompIndex[c])!=m) return false;
	}
	return true;
}

bool TemplateMolecule::checkSymmetricComponents(Molecule *m, ReactantContainer *rc, MappingSet *ms, bool holdMolClearToEnd, vector<MappingSet*> *symmetricMappingSet) {
	//Now go through each of the symmetric sites and try to map them

	//The site picked at each decision made here (see compareAll()), or -1
	vector <int> pickedSite;

	for(int c=0; c<n_symComps; c++)
	{
		//Loop through each of the equivalent components to see if we can match them
		int *molEqComp; int n_molEqComp=0;
		moleculeType->getEquivalencyClass(molEqComp,n_molEqComp,this->symCompName[c]);

		//When the bond on this component can lead to more than one molecule, and
		//the rule changes or tags something beyond it, each choice is a different
		//match (#164).  compareAll() runs the match once per choice; in each run
		//only the picked site's partner is mapped into ms.  The others are still
		//compared, without a mapping set, so whether m matches, and which sites
		//canBeMappedTo lists, are the same in every run.
		//The first run to reach a decision picks the first candidate and notes
		//which candidates' partners match; later runs pick among those.  A run
		//that has failed makes no more decisions.
		int pick = -1, decision = -1;
		bool discovering = false;
		if(s_enumerating && ms!=0 && !holdMolClearToEnd && !s_choiceFailed && symBondPartner[c]!=0
				&& symCompMayFork[c] && symBondPartner[c]->matchMolecule==0) {
			int n_candidates = 0;
			for(int sc=0; sc<n_molEqComp; sc++) {
				if(isSymBondCandidate(m,c,molEqComp[sc])) n_candidates++;
			}
			if(n_candidates>1) {
				decision = s_nextDecision++;
				if(decision==(int)s_choice.size()) {
					s_choice.push_back(0);
					s_nChoices.push_back(n_candidates);
					s_matchingCandidates.push_back(vector <int> ());
					discovering = true;
					pick = 0;
				} else {
					pick = s_matchingCandidates.at(decision).at(s_choice.at(decision));
				}
				if(pickedSite.empty()) pickedSite.assign(n_symComps,-1);
			}
		}
		int candidate = -1;

		//int scStartIndex = keepCanBeMappedArray ? canBeMappedTo.at(c).size(): 0;
		for(int sc=0; sc<n_molEqComp; sc++)
		{
			bool picked = false;
			MappingSet *siteMS = ms;
			if(pick>=0) {
				if(isSymBondCandidate(m,c,molEqComp[sc]) && ++candidate==pick) picked = true;
				else siteMS = 0;
			}


			//first make sure that we can map to this component
			if(compIsAlwaysMapped[molEqComp[sc]]) continue;

			//Now check each constraint to see if things are bound correctly
			if(this->symCompBoundState[c]==TemplateMolecule::EMPTY) {
				if(!m->isBindingSiteOpen(molEqComp[sc])) continue;
			} else if (symCompBoundState[c]==TemplateMolecule::OCCUPIED) {
				if(!m->isBindingSiteBonded(molEqComp[sc])) continue;
			}

			//make sure the states match up
			if(symCompStateConstraint[c]!=TemplateMolecule::NO_CONSTRAINT) {
				if(m->getComponentState(molEqComp[sc])!=this->symCompStateConstraint[c]) {
					continue;
				}
			}


			//Now make sure binding sites match up.  This can be tricky!
			if(symBondPartner[c]!=0) {


				//Grab the template molecule and the actual molecule that we have to compare
				TemplateMolecule *t2=symBondPartner[c];
				Molecule *m2=m->getBondedMolecule(molEqComp[sc]);

				//Check for a matched molecule, if we are already connected to something
				//that has been matched, then we have already compared this guy from the
				//other end (or we will...)
				if(t2->matchMolecule!=0) {
					if(t2->matchMolecule!=m2) {
						continue;
					} else {
						// we have to remember this, even if we can map from the other side, in
						// case we get here before the other side mapped me.
						this->canBeMappedTo.at(c).push_back(molEqComp[sc]);
						continue;
					}
				}


				//Same unchecked partner-template index as in checkBonds above:
				//symBondPartnerCompIndex[c] and tryToMap()'s equivalency-class
				//indices both belong to t2's molecule type and are applied to m2,
				//and the only type check is in the t2->compare(m2,...) reached
				//after them. A molecule of another type cannot match, so skip this
				//candidate before reading it -- `continue` rather than `return
				//false` because this loop is searching the symmetric components
				//for a mapping, and every path under a type mismatch continues.
				if(m2->getMoleculeType()!=t2->getMoleculeType()) {
					continue;
				}

				if(symBondPartnerCompIndex[c]<0) { //Argh!  this means we are symmetric!!
					//See if we can map this bond to one of the symmetric components on m2
					bool canMap = t2->tryToMap(m2,symBondPartnerCompName[c],m,this->symCompName[c]);
					if(canMap) {
						MappingSet* newMS = siteMS;

						if(symmetricMappingSet){
							newMS=rc->pushNextAvailableMappingSet();
						}

						bool match=t2->compare(m2,rc,newMS,holdMolClearToEnd);
						if(match && picked) pickedSite.at(c)=molEqComp[sc];
						if(match && discovering) s_matchingCandidates.at(decision).push_back(candidate);
						if(!match) {
							if(symmetricMappingSet)
								rc->removeMappingSet(newMS->getId());
							continue; 
						} //keep going if we can't match
						else{
							if(symmetricMappingSet) {
								bool isDuplicate = false;
								for (vector<MappingSet*>::iterator msIt = symmetricMappingSet->begin(); msIt != symmetricMappingSet->end(); ++msIt) {
									if (MappingSet::checkForEquality(newMS, *msIt)) {
										isDuplicate = true;
										break;
									}
								}
								if (!isDuplicate) {
									symmetricMappingSet->push_back(newMS);
								} else {
									rc->removeMappingSet(newMS->getId());
								}
							}
						}
					} else {
						continue;
					}
				} else { //Phew!  we can check this guy normally.

					//First, make sure the opposite molecule is connected to this molecule correctly
					Molecule *potentialMatch=m2->getBondedMolecule(symBondPartnerCompIndex[c]);
					if(potentialMatch==nullptr) {
						continue;
					} else if(potentialMatch!=matchMolecule) {
						continue;
					}

					//Now traverse onto this molecule, and make sure we match down the list
					MappingSet* newMS = siteMS;
					/*
					* JJT: if mappingSet is not null keep track of all possible mappings as new mapping sets
					* as new mapping sets in symmetricMappingsets and push/pop accordingly
					*/
					if(symmetricMappingSet ){
						newMS=rc->pushNextAvailableMappingSet();
					}

					bool match=t2->compare(m2,rc,newMS,holdMolClearToEnd);
					if(match && picked) pickedSite.at(c)=molEqComp[sc];
					if(match && discovering) s_matchingCandidates.at(decision).push_back(candidate);
					if(!match) {
						if(symmetricMappingSet ){ 
							rc->removeMappingSet(newMS->getId());
						}
						continue; 
					}
					else if(symmetricMappingSet ){
						bool isDuplicate = false;
						for (vector<MappingSet*>::iterator msIt = symmetricMappingSet->begin(); msIt != symmetricMappingSet->end(); ++msIt) {
							if (MappingSet::checkForEquality(newMS, *msIt)) {
								isDuplicate = true;
								break;
							}
						}
						if (!isDuplicate) {
							symmetricMappingSet->push_back(newMS);
						} else {
							rc->removeMappingSet(newMS->getId());
						}
					}
				}
			}

			//if we got here, then by golly, I think we got a match!  So remember it!
			bool alreadyMappedHere = false;
			for(unsigned int cbm=0; cbm<canBeMappedTo.at(c).size(); cbm++) {
				if(canBeMappedTo.at(c).at(cbm)==molEqComp[sc]) alreadyMappedHere=true;
			}
			if(!alreadyMappedHere) {
				canBeMappedTo.at(c).push_back(molEqComp[sc]);
			}
		}

		//If we couldn't map this symmetric component, then we must quit
		if(canBeMappedTo.at(c).size()==0) {
			return false;
		}

		if(discovering) {
			//From now on this decision picks among the candidates that match.  If
			//the one picked in this run is not among them, the next run takes the
			//first that is.
			const vector <int> &matching = s_matchingCandidates.at(decision);
			s_nChoices.at(decision) = matching.size();
			if(matching.empty() || matching.at(0)!=0) s_choice.at(decision) = -1;
		}

		//The partner at the picked site did not match, so this run maps nothing,
		//and the decisions made under that pick are dropped
		if(decision>=0 && pickedSite.at(c)<0) {
			s_choiceFailed = true;
			s_nextDecision = decision+1;
		}
	}

	//The picked sites must leave a site for every other component, as the
	//sites listed in canBeMappedTo are checked to (isSymMapValid() in compare())
	if(!pickedSite.empty() && !s_choiceFailed && n_symComps>1) {
		vector < vector <int> > allSites = canBeMappedTo;
		for(int c=0; c<n_symComps; c++) {
			if(pickedSite.at(c)>=0) canBeMappedTo.at(c).assign(1,pickedSite.at(c));
		}
		if(!isSymMapValid()) s_choiceFailed = true;
		canBeMappedTo = allSites;
	}

	return true;
}

void TemplateMolecule::mapMolecule(Molecule *m, MappingSet *ms, vector<MappingSet*> *symmetricMappingSet) {
	//If we were given a mappingSet, then map this molecule
	//with all the generators we've got (NOTE that we have to do this BEFORE we
	//look at connected molecules, so that when we clone, we also clone maps onto
	//this molecule
	if(ms!=0) {
		if(symmetricMappingSet && symmetricMappingSet->size() > 0){
		//JJT:if there are multiple mapping sets generate a map for each one of them
		for(vector<MappingSet *>::iterator it=symmetricMappingSet->begin();it!=symmetricMappingSet->end(); ++it){
				for(int i=0;i<n_mapGenerators; i++) {
					mapGenerators[i]->map(*it,m);
				}
			}
		}
		else{ //JJT: otherwise proceed as usual
			for(int i=0;i<n_mapGenerators; i++) {
				mapGenerators[i]->map(ms,m);
			}

		}
	}



}

// A failed nested connected-to match releases only the molecules that it (or
// the matches below it) claimed: the ones in its candidate list, which held
// no claim when the list was built.  Claims made by the outer matches stay,
// so the outer match cannot hand the same molecule to two pattern molecules.
static void releaseMatchesFrom(list <Molecule *> &molList) {
	for(list<Molecule*>::iterator it=molList.begin(); it!=molList.end(); ++it) {
		(*it)->isMatchedTo=0;
	}
}

bool TemplateMolecule::checkConnectedMolecules(Molecule *m, ReactantContainer *rc, MappingSet *ms, bool holdMolClearToEnd, bool head) {
	//Check connected-to molecules
	if(n_connectedTo>0) {

		vector <MappingSet *> lastMappingSets;
		lastMappingSets.push_back(ms);

		list <Molecule *> molList;
		list <Molecule *>::iterator molIter;
		bool hasTraversed = false;

		for(int cTo=0; cTo<this->n_connectedTo; cTo++) {

			if(hasTraversedDownConnectedTo[cTo]) continue;

			if(!hasTraversed) {
				m->traverseBondedNeighborhood(molList,ReactionClass::NO_LIMIT);

				// remove all that are already matched...
				molList.remove_if([](Molecule* mol) { return mol->isMatchedTo != 0; });

				hasTraversed = true;
			}

			bool canMatch=false;
			for(molIter=molList.begin(); molIter!=molList.end(); molIter++) {

				// Check iteration limit
				s_disjointIterCount++;
				if(s_disjointIterCount > MAX_DISJOINT_ITER) {
					static int s_disjointWarnCount = 0;
					if(s_disjointWarnCount++ < 5) {
						cerr << "[WARN] Disjoint pattern matching exceeded " << MAX_DISJOINT_ITER 
							 << " iterations, aborting match" << endl;
						if(s_disjointWarnCount == 5) cerr << "[INFO] Further disjoint warnings suppressed for this session." << endl;
					}
					
					if(head) {
						list <Molecule *> clearList;
						m->traverseBondedNeighborhood(clearList,ReactionClass::NO_LIMIT);
						for(list<Molecule*>::iterator clrIt=clearList.begin(); clrIt!=clearList.end(); ++clrIt) {
							(*clrIt)->isMatchedTo=0;
						}
					} else {
						releaseMatchesFrom(molList);
					}
					return false;
				}

				if((*molIter)->isMatchedTo!=0) continue;

				// OPTIMIZATION: Check if types match - this is true O(N) filtering
				if((*molIter)->getMoleculeType() != connectedTo[cTo]->moleculeType) continue;

				// OPTIMIZATION: Check if this molecule already failed to match this template
				// in this session. This handles the O(N^k) recursion blowup.
				if(s_failedMatchCache.find({connectedTo[cTo], (*molIter)}) != s_failedMatchCache.end()) continue;

				bool canMatchThis = false;
				connectedTo[cTo]->hasTraversedDownConnectedTo[otherTemplateConnectedToIndex[cTo]]=true;

				if(!connectedToHasRxnCenter[cTo]) {
					canMatchThis=connectedTo[cTo]->compare((*molIter),0,0,holdMolClearToEnd);
					if(canMatchThis) { canMatch=true; break; }
				}
				else {
					canMatchThis=connectedTo[cTo]->compare((*molIter),rc,lastMappingSets.at(lastMappingSets.size()-1),holdMolClearToEnd);
					if(canMatchThis) {
						rc->notifyPresenceOfClonedMappings();
						canMatch = true;
						MappingSet * newMS = rc->pushNextAvailableMappingSet();
						MappingSet::clone(lastMappingSets.at(lastMappingSets.size()-1),newMS);
						lastMappingSets.push_back(newMS);
					}
				}
				
				// If we failed, cache the result to avoid redundant expensive recursions
				if(!canMatchThis) {
					s_failedMatchCache.insert({connectedTo[cTo], (*molIter)});
				}

				// If we hit the limit in a recursive call, bail out immediately
				if(s_disjointIterCount > MAX_DISJOINT_ITER) break;
			}
			
			if(!canMatch) {
				// We also need to fail fast here if the limit was hit inside the loop
				if(s_disjointIterCount > MAX_DISJOINT_ITER) {
					return false;
				}
				if(head) {
					list <Molecule *> clearList;
					m->traverseBondedNeighborhood(clearList,ReactionClass::NO_LIMIT);
					for(list<Molecule*>::iterator clrIt=clearList.begin(); clrIt!=clearList.end();++clrIt) {
						(*clrIt)->isMatchedTo=0;
					}
				} else {
					releaseMatchesFrom(molList);
				}
				return false;
			}
		}

		if(lastMappingSets.size()>1) {
			lastMappingSets.at(lastMappingSets.size()-2)->clearClonedMapping();
			rc->removeMappingSet(lastMappingSets.at(lastMappingSets.size()-1)->getId());
		}

		// Only the outermost disjoint match releases the molecules its
		// connected-to templates claimed.  A nested match keeps them claimed so
		// that a later connected-to template of an outer match cannot map the
		// same molecule again (two pattern molecules must map to two distinct
		// molecules); the outermost match clears them when it finishes.
		if(head) {
			for(molIter=molList.begin(); molIter!=molList.end(); molIter++) {
				(*molIter)->isMatchedTo=0;
			}
		}
		
	}
	return true;
}

bool TemplateMolecule::compare(Molecule *m, ReactantContainer *rc, MappingSet *ms, bool holdMolClearToEnd, vector<MappingSet*> *symmetricMappingSet)
{
	// Fast path when no reaction is being profiled (#177): avoid per-call
	// System lookup and profiler RAII scopes in the hot recursive matcher.
#if defined(__GNUC__) || defined(__clang__)
	if (__builtin_expect(NFsimProfile::hasAnyActiveReaction(), 0)) {
#else
	if (NFsimProfile::hasAnyActiveReaction()) {
#endif
		return compareProfiled(m, rc, ms, holdMolClearToEnd, symmetricMappingSet);
	}
	return compareImpl(m, rc, ms, holdMolClearToEnd, symmetricMappingSet);
}

bool TemplateMolecule::compareProfiled(Molecule *m, ReactantContainer *rc, MappingSet *ms, bool holdMolClearToEnd, vector<MappingSet*> *symmetricMappingSet)
{
	System *profileSystem = 0;
	if (m != 0 && m->getMoleculeType() != 0)
		profileSystem = m->getMoleculeType()->getSystem();
	ProfileConnectivityScope profileConnectivityScope(
		profileSystem, PROFILE_CONNECTIVITY_MATCHING);
	struct ProfileCompareScope {
		System *system;
		bool enabled;
		ProfileCompareScope(System *s) : system(s), enabled(false) {
			enabled = system != 0 && system->isProfileReactionActive();
			if (enabled) system->beginProfileTemplateCompare();
		}
		~ProfileCompareScope() {
			if (enabled) system->endProfileTemplateCompare();
		}
	} profileCompareScope(profileSystem);

	return compareImpl(m, rc, ms, holdMolClearToEnd, symmetricMappingSet);
}

bool TemplateMolecule::compareImpl(Molecule *m, ReactantContainer *rc, MappingSet *ms, bool holdMolClearToEnd, vector<MappingSet*> *symmetricMappingSet)
{

	// Track if we're in a nested disjoint match to prevent counter reset
	bool isRealHead = false;  // True only for the outermost disjoint pattern

	if(!s_skipConnectedTo && this->n_connectedTo>0) {
		holdMolClearToEnd = true;
		// Only set isRealHead if we're not already in a disjoint match
		if(!s_inDisjointMatch) {
			isRealHead = true;
			s_inDisjointMatch = true;
			s_disjointIterCount = 0;
			s_failedMatchCache.clear();
		}
	} else if(s_skipConnectedTo) {
		holdMolClearToEnd = true;
	}

	// Local RAII-style guard to ensure s_inDisjointMatch is ALWAYS reset on exit
	struct DisjointMatchGuard {
		bool active;
		DisjointMatchGuard(bool a) : active(a) {}
		~DisjointMatchGuard() { if(active) TemplateMolecule::s_inDisjointMatch = false; }
	} guard(isRealHead);


	//First check if we've been here before, and return accordingly
	if(this->matchMolecule!=0) {
		if(matchMolecule==m) { return true; }
		else {
			clear(); return false;
		}
	}

	if(m->isMatchedTo!=0) {
		if(m->isMatchedTo!=this) {
			clear();
			return false;
		}
	}

	//Make sure we are of the same type
	if(m->getMoleculeType()!=this->moleculeType) {
		clear(); return false;
	}

	// Check compartment constraint
	if (this->compartment != NULL) {
		if (m->getCompartment() != this->compartment) {
			clear(); return false;
		}
	}

	// Check species-level compartment constraint (@C: prefix)
	if (this->speciesCompartment != NULL) {
		if (m->getSpeciesCompartment() != this->speciesCompartment) {
			clear(); return false;
		}
	}


	if(!checkBasicComponents(m)) {
		clear(); return false;
	}

	//Good, good - everything matches so let's set our match molecule
	matchMolecule = m;
	m->isMatchedTo=this;
	if(s_componentClaimedMols != nullptr) {
		s_componentClaimedMols->push_back(m);
	}

	if(!checkBonds(m, rc, ms, holdMolClearToEnd)) {
		clear(); return false;
	}

	if(!checkSymmetricComponents(m, rc, ms, holdMolClearToEnd, symmetricMappingSet)) {
		clear(); return false;
	}

	//Great, if we got here, everything matched up, all components can be mapped, and
	//we just have to double check if our mappings are valid...

	if(this->n_symComps>1) {
		if(!isSymMapValid()) {
			//oh no!  we were so close, but in the end, we couldn't get a unique
			//mapping onto all of the identical components
			clear(); return false;
		}
	}

	mapMolecule(m, ms, symmetricMappingSet);

	if(!s_skipConnectedTo && !checkConnectedMolecules(m, rc, ms, holdMolClearToEnd, isRealHead)) {
		clear(); return false;
	}

	///  End handle connected-to



	if(holdMolClearToEnd) {
		if(isRealHead) {
			// clear out anything that is dangling
			list <Molecule *> molList;
			list <Molecule *>::iterator molIter;
			m->traverseBondedNeighborhood(molList,ReactionClass::NO_LIMIT);
			for(molIter=molList.begin(); molIter!=molList.end();molIter++) {
				(*molIter)->isMatchedTo=0;
			}
			clear();
		} else {
			this->clearTemplateOnly();
		}
	} else {
		clear();
	}

	return true;
}


bool TemplateMolecule::compareAll(Molecule *m, ReactantContainer *rc, vector<MappingSet*> &matches)
{
	matches.clear();

	//A pattern with disjoint parts, such as A().B(), clones its mapping sets
	//as it matches; it is matched as it always was.
	if(n_connectedTo>0) {
		MappingSet *ms = rc->pushNextAvailableMappingSet();
		vector <MappingSet *> symmetricMappingSet;
		if(!compare(m,rc,ms,false,&symmetricMappingSet)) {
			rc->removeMappingSet(ms->getId());
			for(unsigned int i=0; i<symmetricMappingSet.size(); i++) {
				rc->removeMappingSet(symmetricMappingSet.at(i)->getId());
			}
			return false;
		}
		if(symmetricMappingSet.size()>0) {
			rc->removeMappingSet(ms->getId());
			matches = symmetricMappingSet;
		} else {
			matches.push_back(ms);
		}
		return true;
	}

	//Run the match once for each combination of the sites picked at the
	//decisions it reaches (see checkSymmetricComponents()).  After each run
	//the last decision that has a site left moves on to it, and the decisions
	//after it are dropped, to be reached again.
	s_choice.clear();
	s_nChoices.clear();
	s_matchingCandidates.clear();
	s_enumerating = true;
	do {
		s_nextDecision = 0;
		s_choiceFailed = false;
		MappingSet *ms = rc->pushNextAvailableMappingSet();
		if(!compare(m,rc,ms)) {
			//Whether m matches does not depend on the sites picked, so this
			//is the first run
			rc->removeMappingSet(ms->getId());
			break;
		}

		//Keep a match unless an earlier one maps the same molecules the same
		//way (tags aside, see MappingSet::checkForEquality())
		bool keep = !s_choiceFailed;
		for(unsigned int i=0; keep && i<matches.size(); i++) {
			if(MappingSet::checkForEquality(matches.at(i),ms)) keep = false;
		}
		if(keep) matches.push_back(ms);
		else rc->removeMappingSet(ms->getId());

		s_choice.resize(s_nextDecision);
		s_nChoices.resize(s_nextDecision);
		s_matchingCandidates.resize(s_nextDecision);
		while(!s_choice.empty() && s_choice.back()+1>=s_nChoices.back()) {
			s_choice.pop_back();
			s_nChoices.pop_back();
			s_matchingCandidates.pop_back();
		}
		if(!s_choice.empty()) s_choice.back()++;
	} while(!s_choice.empty());
	s_enumerating = false;

	return !matches.empty();
}


/** To match two template molecules
 * I will closely follow the 'compare' function above for
 * comparing a TemplateMolecule and a Molecule.
 * @author Arvind Rasi Subramaniam
 * @param tm - Template molecule to match against
 * @return true or false
 */
bool TemplateMolecule::isTemplateCompatible(TemplateMolecule * tm) {
	// Make sure the TMs are of the same type
	if(tm->getMoleculeType() != getMoleculeType()) {
		return false;
	}

	// Check for compartment compatibility
	if (this->compartment != NULL && tm->compartment != NULL) {
		if (this->compartment != tm->compartment) {
			return false;
		}
	}
	if (this->speciesCompartment != NULL && tm->speciesCompartment != NULL) {
		if (this->speciesCompartment != tm->speciesCompartment) {
			return false;
		}
	}


	// If there is no overlap between the components of the two TemplateMolecules,
	// then they are compatible
	vector <int> allComps;
	vector <int> allComps_tm;
	for (int i=0;i<n_emptyComps;i++) allComps.push_back(emptyComps[i]);
	for (int i=0;i<n_occupiedComps;i++) allComps.push_back(occupiedComps[i]);
	for (int i=0;i<n_bonds;i++) allComps.push_back(bondComp[i]);
	for (int i=0;i<tm->n_emptyComps;i++) allComps_tm.push_back(tm->emptyComps[i]);
	for (int i=0;i<tm->n_occupiedComps;i++) allComps_tm.push_back(tm->occupiedComps[i]);
	for (int i=0;i<tm->n_bonds;i++) allComps_tm.push_back(tm->bondComp[i]);
	//

	// Check each component of one TM against all components of other TM
	bool compOverlap = false;
	for (int i : allComps) {
		if (find(allComps_tm.begin(), allComps_tm.end(), i) != allComps_tm.end()) {
			compOverlap = true;
			break;
		}
	}
	// Still no overlap, so return
	if (compOverlap == false) return true;



	vector <int>::iterator it;
	// Check that sites that are occupied in one TemplateMolecule
	// are not specified to be empty in the other TemplateMolecule
	for (int i=0; i < n_occupiedComps; ++i) {
		for(int j=0; j<tm->n_emptyComps; j++) {
			if (tm->emptyComps[j] == occupiedComps[i]) return false;
		}
	}
	// Check that sites that are empty in one TemplateMolecule
	// are not specified to be occupied in the other TemplateMolecule
	for (int i=0; i < n_emptyComps; ++i) {
		for(int j=0; j<tm->n_occupiedComps; j++) {
			if (tm->occupiedComps[j] == emptyComps[i]) return false;
		}
	}
	// Check that sites that are empty in one TemplateMolecule
	// are not bonded in the other TemplateMolecule
	for (int i=0; i < n_emptyComps; ++i) {
		for(int j=0; j<tm->n_bonds; j++) {
			if (tm->bondComp[j] == emptyComps[i]) return false;
		}
	}

	// If a state is constrained, make sure that it is either not
	// constrained or excluded in the target tm, or if it is,
	// that the constraint or exclusion are not incompatible between
	// the two templatemolecules
	for (int i=0; i < n_compStateConstraint; ++i) {
		for(int j=0; j<tm->n_compStateConstraint; j++) {
			if (tm->compStateConstraint_Comp[j] == compStateConstraint_Comp[i]) {
					if (compStateConstraint_Constraint[i] != tm->compStateConstraint_Constraint[j]) {
						return false;
					}
			} 
		}
		for(int j=0; j<tm->n_compStateExclusion; j++) {
			if (tm->compStateExclusion_Comp[j] == compStateConstraint_Comp[i]) {
					if (compStateConstraint_Constraint[i] != tm->compStateExclusion_Exclusion[j]) {
						return false;
					}
			} 
		}
	}

	//  Repeat the above but now for all excluded states in the
	// current TemplateMolecule
	for (int i=0; i < n_compStateExclusion; ++i) {
		for(int j=0; j<tm->n_compStateConstraint; j++) {
			if (tm->compStateConstraint_Comp[j] == compStateExclusion_Comp[i]) {
					if (compStateExclusion_Exclusion[i] != tm->compStateConstraint_Constraint[j]) {
						return false;
					}
			} 
		}
		for(int j=0; j<tm->n_compStateExclusion; j++) {
			if (tm->compStateExclusion_Comp[j] == compStateExclusion_Comp[i]) {
					if (compStateExclusion_Exclusion[i] != tm->compStateExclusion_Exclusion[j]) {
						return false;
					}
			} 
		}
	}

	// Make sure that components are bonded to the same partner at the same componentindex if
	// the bonds are specified in both TemplateMolecules
	for(int b=0; b<n_bonds; b++) {

		//The binding site must not be be among the empty components on the other template molecule
		for(int j=0; j<tm->n_emptyComps; j++) {
			if (tm->emptyComps[j] == bondComp[b]) {
				return false;
			} 
		}

		//Check if this component is among the bondComps in the target TemplateMolecule
		for(int j=0; j<tm->n_bonds; j++) {
			if (tm->bondComp[j] == bondComp[b]) {
				// find the bond number in the target molecule that matches bond Component

				// If the two bonding partners are not same molecule type, then return false.
				// Assuming here that the second Template has a bond partner since it is
				// the comp is in the list of bondComps.
				if (bondPartner[b]->getMoleculeType() != tm->bondPartner[j]->getMoleculeType()) return false;

				// If the two bonding partners are not bonded on the same site, then return false
				if (bondPartnerCompIndex[b] != tm->bondPartnerCompIndex[j]) return false;
			} 
		}
	}

	// We got this far, so all matches above did not raise any red flag
	return true;
}

bool TemplateMolecule::sharesSpecifiedComponentWith(TemplateMolecule *tm) {
	// Different molecule types never share components.
	if (tm->getMoleculeType() != getMoleculeType()) return false;

	// A template that constrains no components matches any molecule of this
	// type (e.g. a bare pattern or a bare synthesis product), so it must stay
	// connected to every compatible template.
	bool thisSpecified = n_emptyComps > 0 || n_occupiedComps > 0
			|| n_bonds > 0 || n_compStateConstraint > 0
			|| n_compStateExclusion > 0 || n_symComps > 0
			|| !bondExclusions.empty();
	bool otherSpecified = tm->n_emptyComps > 0 || tm->n_occupiedComps > 0
			|| tm->n_bonds > 0 || tm->n_compStateConstraint > 0
			|| tm->n_compStateExclusion > 0 || tm->n_symComps > 0
			|| !tm->bondExclusions.empty();
	if (!thisSpecified || !otherSpecified) return true;

	// Symmetric sites expand to whole equivalency classes; resolving exact
	// overlap is not local, so stay conservative here.
	if (n_symComps > 0 || tm->n_symComps > 0) return true;

	// Otherwise require at least one explicitly specified component of this
	// template to also be specified on the other template. Reuse
	// isMoleculeTypeAndComponentPresent so equivalency-free membership matches
	// areMoleculeTypeAndComponentPresent exactly.
	for (int i=0; i<n_emptyComps; i++)
		if (tm->isMoleculeTypeAndComponentPresent(moleculeType, emptyComps[i])) return true;
	for (int i=0; i<n_occupiedComps; i++)
		if (tm->isMoleculeTypeAndComponentPresent(moleculeType, occupiedComps[i])) return true;
	for (int i=0; i<n_bonds; i++)
		if (tm->isMoleculeTypeAndComponentPresent(moleculeType, bondComp[i])) return true;
	for (int i=0; i<n_compStateConstraint; i++)
		if (tm->isMoleculeTypeAndComponentPresent(moleculeType, compStateConstraint_Comp[i])) return true;
	for (int i=0; i<n_compStateExclusion; i++)
		if (tm->isMoleculeTypeAndComponentPresent(moleculeType, compStateExclusion_Comp[i])) return true;
	for (size_t i=0; i<bondExclusions.size(); i++)
		if (tm->isMoleculeTypeAndComponentPresent(moleculeType, bondExclusions[i].compIndex)) return true;
	return false;
}


string addStateConstraint(string original, string compName, string newConstraint)
{
	string::size_type id1 = original.find("(",0);
	string::size_type idx = original.find(compName,id1);
	if(idx!=string::npos) {
		return original.insert(idx+compName.size(),newConstraint);
	}

	//if we couldn't fid this state in the string already, then it only appears in the
	//state constraint list, and so we must add a wild card to the bonded state as well
	//This is why you have to add the bonds first.
	return original+compName+newConstraint+"!?,";
}

//Returns true if something changed, false otherwise
// side effects: updates the original string
string addBondConstraint(string original, string compName, int bondNumber)
{
	string::size_type id1 = original.find("(",0);
	string::size_type idx = original.find(compName,id1);
	if(idx!=string::npos) {
		//Only add it if it wasn't added before
		if(original.at(idx+compName.size())=='!')
			return original;
		return original.insert(idx+compName.size(),"!"+NFutil::toString(bondNumber));
	}
	return original+compName+"!"+NFutil::toString(bondNumber)+",";
}



string TemplateMolecule::getPatternString() {

	vector <TemplateMolecule *> tmList;
	vector <string> patternString;
	TemplateMolecule::traverse(this,tmList,false);

	//First put in the basic information, from non symmetric constraints...
	unsigned int tmListSize = tmList.size();
	for(unsigned int t=0; t<tmListSize; t++) {
		TemplateMolecule *tm = tmList.at(t);
		//tm->printDetails(cout);
		MoleculeType * mt = tm->getMoleculeType();

		ostringstream oss;
		oss << mt->getName() << "(";

		//Go through and assign empty or occupied binding sites
		for(int c=0; c<tm->n_emptyComps; c++)
			oss << mt->getComponentName(tm->emptyComps[c]) << ",";
		for(int c=0; c<tm->n_occupiedComps; c++)
			oss << mt->getComponentName(tm->occupiedComps[c]) << "!+,";

		patternString.push_back(oss.str());
	}
//	for(unsigned int t=0; t<tmList.size(); t++) {
//		string str = patternString.at(t);
//		cout<<"1: "<<str<<endl;
//	}

	//Now, put in the bond connections
	int bondNumber = 1;
	for(unsigned int t=0; t<tmList.size(); t++) {
		TemplateMolecule *tm = tmList.at(t);
		string str = patternString.at(t);

		for(int c=0; c<tm->n_bonds; c++) {
			if(tm->bondPartner[c] == NULL) {
				string newStr = addBondConstraint(str,tm->bondCompName[c],bondNumber);
				if(newStr.compare(str)!=0){
					str = newStr;
					bondNumber++;
				}
				continue;
			}
			//If we are bonded to an equivalent component, then we skip this and handle it later
			if(tm->bondPartner[c]->moleculeType->isEquivalentComponent(tm->bondPartnerCompName[c])) continue;

			string newStr = addBondConstraint(str,tm->bondCompName[c],bondNumber);
			if(newStr.compare(str)!=0){
				str = newStr;
				for(unsigned int k=0; k<tmList.size(); k++) {
					if(tm->bondPartner[c]==tmList.at(k)) {
						patternString.at(k)=addBondConstraint(patternString.at(k),tm->bondPartnerCompName[c],bondNumber);
						break;
					}
				}
				bondNumber++;
			}
		}

		patternString.at(t)=str;
	}
//	for(unsigned int t=0; t<tmList.size(); t++) {
//		string str = patternString.at(t);
//		cout<<"2: "<<str<<endl;
//	}

	//Put in the component states (MUST BE DONE AFTER PUTTING IN THE BONDS!)
	for(unsigned int t=0; t<tmList.size(); t++) {
		TemplateMolecule *tm = tmList.at(t);
		MoleculeType * mt = tm->getMoleculeType();
		string str = patternString.at(t);


		//Add in the states
		for(int c=0; c<tm->n_compStateConstraint; c++)
		{
			string compName = mt->getComponentName(tm->compStateConstraint_Comp[c]);
			string compState = mt->getComponentStateName(tm->compStateConstraint_Comp[c], tm->compStateConstraint_Constraint[c]);
			str = addStateConstraint(str,compName, "~"+compState);
		}

		patternString.at(t)=str;
	}
//	for(unsigned int t=0; t<tmList.size(); t++) {
//		string str = patternString.at(t);
//		cout<<"3: "<<str<<endl;
//	}


	//We need to create these vectors to remember if we are connecting
	//a symmetric component to another symmetric component, so that we can
	//correctly label the bond numbers
	vector <int> knownBondTMindex;
	vector <int> knownBondCompIndex;
	vector <int> knownBondNumber;


	//Put in the symmetric components
	for(unsigned int t=0; t<tmList.size(); t++) {
		TemplateMolecule *tm = tmList.at(t);
		MoleculeType * mt = tm->getMoleculeType();
		string str = patternString.at(t);

		for(int c=0; c<tm->n_symComps; c++)
		{
			str+=tm->symCompName[c];
			if(tm->symCompStateConstraint[c]!=TemplateMolecule::NO_CONSTRAINT) {
				int compIndex = mt->getCompIndexFromName(tm->symCompName[c]+"1");
				str+="~"+mt->getComponentStateName(compIndex,tm->symCompStateConstraint[c]);
			}

			if(tm->symBondPartner[c]!=0) {

				int currentBondNumber = -1;
				for(unsigned int jj=0; jj<knownBondTMindex.size(); jj++) {
					if(knownBondTMindex.at(jj)==t && knownBondCompIndex.at(jj)==c) {
						currentBondNumber = knownBondNumber.at(jj);
					}
				}

				if(currentBondNumber!=-1) {
					//Handle the case that we already know this bond number...
					str+="!"+NFutil::toString(currentBondNumber);
				}
				else if(tm->symBondPartner[c]->moleculeType->isEquivalentComponent(tm->symBondPartnerCompName[c])) {
					//Handle the case where the symBondPartner is connected to some other sym component
					for(unsigned int k=0; k<tmList.size(); k++) {
						if(tm->symBondPartner[c] == tmList.at(k)) {
							if((int)k>c) {  //check here, so we only add this bond in once
								str+="!"+NFutil::toString(bondNumber);

								//remember that we added this bond number here
								knownBondTMindex.push_back(k);
								TemplateMolecule *tm2 = tm->symBondPartner[c];
								bool found = false;
								for(int kk=0; kk<tm2->n_symComps; kk++) {
									if(tm2->symBondPartner[kk]==tm) {
										knownBondCompIndex.push_back(kk);
										found = true; break;
									}
								}
								if(!found) {
									cout.flush();
									cerr<<"WARNING!  Problems in templateMolecule function getPatternString()"<<endl;
									knownBondCompIndex.push_back(-1);
								}
								knownBondNumber.push_back(bondNumber);
								bondNumber++;
							}
						}
					}

				} else {
					//Handle the case where the symBondPartner is connected to a non-sym component
					str+="!"+NFutil::toString(bondNumber);
					for(unsigned int k=0; k<tmList.size(); k++) {
						if(tm->symBondPartner[c] == tmList.at(k)) {
							patternString.at(k)=addBondConstraint(patternString.at(k),tm->symBondPartnerCompName[c],bondNumber);
							break;
						}
					}
					bondNumber++;
				}

			}
			else if(tm->symCompBoundState[c]==TemplateMolecule::OCCUPIED) {
				str+="!+";
			} else if(tm->symCompBoundState[c]==TemplateMolecule::NO_CONSTRAINT) {
				str+="!?";
			}
			str+=",";
		}
		patternString.at(t)=str;
	}
//	for(unsigned int t=0; t<tmList.size(); t++) {
//		string str = patternString.at(t);
//		cout<<"4: "<<str<<endl;
//	}


	//Finally, put them all together
	string finalString = "";
	for(unsigned int ps=0; ps<patternString.size(); ps++) {
		if(ps>0) finalString+=".";

		string str = patternString.at(ps);
		//Take out the last inserted comma, if there was one
		if(str.at(str.size()-1)==',') str = str.substr(0,str.size()-1);
		finalString +=str + ")";
	}

	return finalString;
}
void TemplateMolecule::printPattern() {
	printPattern(cout);
}
void TemplateMolecule::printPattern(ostream &o) {
	o<<getPatternString();
}
















template <typename F>
static bool checkMapping(int n, F matcher) {
	std::vector<bool> mapped(n, false);
	for(int i=0; i<n; i++) {
		for(int j=0; j<n; j++) {
			if(!mapped[j] && matcher(i, j)) {
				mapped[j] = true;
				break;
			}
		}
	}
	for(int j=0; j<n; j++) {
		if(!mapped[j]) return false;
	}
	return true;
}

bool TemplateMolecule::checkSymmetry(TemplateMolecule *tm1, TemplateMolecule *tm2, string bSite1, string bSite2)
{
	//first, they have to be of the same type
	if(tm1->getMoleculeType()->getTypeID() != tm2->getMoleculeType()->getTypeID())
		return false;

	//Next, they can only be symmetric if the binding site is the same
	if( bSite1.compare(bSite2)!=0 ) return false;

	// traverse both templates, the numbers on either side must match
	vector <TemplateMolecule *> t1Partners;
	TemplateMolecule::traverse(tm1,t1Partners,false);
	vector <TemplateMolecule *> t2Partners;
	TemplateMolecule::traverse(tm2,t2Partners,false);

	if(t1Partners.size()!=t2Partners.size()) return false;


	//Now compare the numbers of basic states, they must all match
	if(tm1->n_compStateConstraint != tm2->n_compStateConstraint) return false;
	if(tm1->n_compStateExclusion != tm2->n_compStateExclusion) return false;
	if(tm1->n_connectedTo != tm2->n_connectedTo) return false;
	if(tm1->n_emptyComps != tm2->n_emptyComps) return false;
	if(tm1->n_occupiedComps != tm2->n_occupiedComps) return false;
	if(tm1->n_symComps != tm2->n_symComps) return false;
	if(tm1->n_bonds != tm2->n_bonds) return false;
	if(tm1->bondExclusions.size() != tm2->bondExclusions.size()) return false;


	// now make sure that for each of those basic states, we can map every single one correctly
	if (!checkMapping(tm2->n_compStateConstraint, [&](int i, int j) {
		return tm1->compStateConstraint_Comp[i] == tm2->compStateConstraint_Comp[j] &&
		       tm1->compStateConstraint_Constraint[i] == tm2->compStateConstraint_Constraint[j];
	})) return false;

	////////////////////////////////////////////////////////////////////////
	if (!checkMapping(tm2->n_compStateExclusion, [&](int i, int j) {
		return tm1->compStateExclusion_Comp[i] == tm2->compStateExclusion_Comp[j] &&
		       tm1->compStateExclusion_Exclusion[i] == tm2->compStateExclusion_Exclusion[j];
	})) return false;

	if (!checkMapping(static_cast<int>(tm2->bondExclusions.size()), [&](int i, int j) {
		const BondExclusion &a = tm1->bondExclusions[static_cast<size_t>(i)];
		const BondExclusion &b = tm2->bondExclusions[static_cast<size_t>(j)];
		return a.compIndex == b.compIndex &&
		       a.partnerType == b.partnerType &&
		       a.partnerCompIndex == b.partnerCompIndex &&
		       a.partnerEqClass == b.partnerEqClass &&
		       a.partnerCompartment == b.partnerCompartment &&
		       a.partnerStates == b.partnerStates;
	})) return false;

	////////////////////////////////////////////////////////////////////////
	if (!checkMapping(tm2->n_emptyComps, [&](int i, int j) {
		return tm1->emptyComps[i] == tm2->emptyComps[j];
	})) return false;

	////////////////////////////////////////////////////////////////////////
	if (!checkMapping(tm2->n_occupiedComps, [&](int i, int j) {
		return tm1->occupiedComps[i] == tm2->occupiedComps[j];
	})) return false;

	////////////////////////////////////////////////////////////////////////
	if (!checkMapping(tm2->n_connectedTo, [&](int i, int j) {
		return tm1->connectedTo[i]->getMoleculeType()->getTypeID() ==
		       tm2->connectedTo[j]->getMoleculeType()->getTypeID();
	})) return false;

	////////////////////////////////////////////////////////////////////////
	if (!checkMapping(tm2->n_bonds, [&](int i, int j) {
		if (tm1->bondComp[i] == tm2->bondComp[j] &&
		    tm1->bondPartnerCompName[i].compare(tm2->bondPartnerCompName[j]) == 0) {

			//First make sure the bond partner exists (it might not be there
			//if we are calling from the finding symmetry about a bond because
			//we would have had to remove a bond!)
			if (tm1->bondPartner[i] == NULL && tm2->bondPartner[j] == NULL) {
				//If they are both null, then that makes sense and we
				//can map this site.
				return true;
			}

			//If one or the other is null, then we could not map
			if (tm1->bondPartner[i] != NULL && tm2->bondPartner[j] != NULL) {
				//then we can actually check the bond partner because we know it exists
				return tm1->bondPartner[i]->getMoleculeType()->getTypeID() ==
				       tm2->bondPartner[j]->getMoleculeType()->getTypeID();
			}
		}
		return false;
	})) return false;






	// We can accomplish this simply and robustly by comparing their string representations.
	// This avoids a full recursive structural comparison.
	if (tm1->getPatternString() == tm2->getPatternString()) {
		return true;
	}
	return false;
}


bool TemplateMolecule::checkSymmetryAroundBond(TemplateMolecule *tm1, TemplateMolecule *tm2, string bSite1, string bSite2)
{
	//first, they have to be of the same type
	if(tm1->getMoleculeType()->getTypeID() != tm2->getMoleculeType()->getTypeID())
		return false;

	//second, they must have the same site name
	if( bSite1.compare(bSite2)!=0 ) return false;


	// now our strategy is to find how they are connected
	// they must be connected explicitly through a bond (not through a connected-to
	// syntax) because we can only remove bonds that are explicitly labeled.
	for(int i=0; i<tm1->n_bonds; i++) {
		if(tm1->bondCompName[i].compare(bSite1)==0) {
			if(tm1->bondPartner[i]==tm2) {
				if(tm1->bondPartnerCompName[i].compare(bSite2)==0) {

					// WHEN WE GET HERE, WE KNOW WE HAVE FOUND THE BOND FROM TM1

					// so now search in tm2
					for(int j=0; j<tm2->n_bonds; j++) {
							if(tm2->bondCompName[j].compare(bSite2)==0) {
								if(tm2->bondPartner[j]==tm1) {

									// WHEN WE GET HERE, WE KNOW WE HAVE FOUND THE BOND FROM TM2

									//Step 1: remove the bond.
									tm1->bondPartner[i]=NULL;
									tm2->bondPartner[j]=NULL;

									//Step 2: figure out the deal using our other check symmetry function
									bool isSymmetric = checkSymmetry(tm1, tm2, bSite1, bSite2);

									//Step 3: always reassemble the bond, unless you enjoy segfaults
									tm1->bondPartner[i]=tm2;
									tm2->bondPartner[j]=tm1;

									//Step 4: tell the boss what we were asked
									return isSymmetric;

								}
							}
					}


					vector <TemplateMolecule *> t1Partners;
					TemplateMolecule::traverse(tm1,t1Partners,false);
					tm1->bondPartner[i]=tm2;
				} else {
					cerr<<"Internal error when checking symmetry around a bond for unbinding."<<endl;
					exit(1);
				}
			} else {
				cerr<<"Internal error when checking symmetry around a bond for unbinding."<<endl;
				exit(1);
			}
		}
	}



	// If we got here, somehow, then we couldn't find the bond!  this means we have problems.
	cerr<<"Internal error when checking symmetry around a bond for unbinding."<<endl;
	exit(1);





	return true;
}

bool TemplateMolecule::isMoleculeTypeAndComponentPresent(MoleculeType * mt, int cIndex) {
	if (this->getMoleculeType() != mt) return false;
	
	// First make a joint vector of components specified in the TemplateMolecule
	for(int i=0; i<n_emptyComps; i++) {
		if (this->emptyComps[i] == cIndex) return true;
	}
	for(int i=0; i<n_occupiedComps; i++) {
		if (this->occupiedComps[i] == cIndex) return true;
	}
	for(int i=0; i<n_bonds; i++) {
		if (this->bondComp[i] == cIndex) return true;
	}
	for(int i=0; i<n_compStateConstraint; i++) {
		if (this->compStateConstraint_Comp[i] == cIndex) return true;
	}
	for(int i=0; i<n_compStateExclusion; i++) {
		if (this->compStateExclusion_Comp[i] == cIndex) return true;
	}
	for(size_t i=0; i<bondExclusions.size(); i++) {
		if (this->bondExclusions[i].compIndex == cIndex) return true;
	}
	for(int c=0; c<n_symComps; c++) {
		int *molEqComp; int n_molEqComp=0;
		moleculeType->getEquivalencyClass(molEqComp, n_molEqComp, this->symCompName[c]);
		for(int sc=0; sc<n_molEqComp; sc++) {
			if (molEqComp[sc] == cIndex) return true;
		}
	}
	
	return false;
}

bool TemplateMolecule::hasIdenticalSingleMoleculePattern(const TemplateMolecule *other) const {
	if (other == 0) return false;
	if (this->moleculeType != other->moleculeType) return false;
	if (this->compartment != other->compartment) return false;
	if (this->n_bonds != 0 || other->n_bonds != 0) return false;
	if (this->n_symComps != 0 || other->n_symComps != 0) return false;
	if (this->n_connectedTo != 0 || other->n_connectedTo != 0) return false;

	auto sameIntSet = [](const int *a, int na, const int *b, int nb) {
		std::vector<int> va(a, a + na);
		std::vector<int> vb(b, b + nb);
		std::sort(va.begin(), va.end());
		va.erase(std::unique(va.begin(), va.end()), va.end());
		std::sort(vb.begin(), vb.end());
		vb.erase(std::unique(vb.begin(), vb.end()), vb.end());
		return va == vb;
	};
	auto samePairSet = [](const int *a1, const int *a2, int na,
	                      const int *b1, const int *b2, int nb) {
		std::vector<std::pair<int, int> > va;
		va.reserve(na);
		for (int i = 0; i < na; ++i) va.push_back(std::make_pair(a1[i], a2[i]));
		std::vector<std::pair<int, int> > vb;
		vb.reserve(nb);
		for (int i = 0; i < nb; ++i) vb.push_back(std::make_pair(b1[i], b2[i]));
		std::sort(va.begin(), va.end());
		va.erase(std::unique(va.begin(), va.end()), va.end());
		std::sort(vb.begin(), vb.end());
		vb.erase(std::unique(vb.begin(), vb.end()), vb.end());
		return va == vb;
	};

	if (!sameIntSet(this->emptyComps, this->n_emptyComps,
	                other->emptyComps, other->n_emptyComps)) return false;
	if (!sameIntSet(this->occupiedComps, this->n_occupiedComps,
	                other->occupiedComps, other->n_occupiedComps)) return false;
	if (!samePairSet(this->compStateConstraint_Comp, this->compStateConstraint_Constraint, this->n_compStateConstraint,
	                 other->compStateConstraint_Comp, other->compStateConstraint_Constraint, other->n_compStateConstraint)) return false;
	if (!samePairSet(this->compStateExclusion_Comp, this->compStateExclusion_Exclusion, this->n_compStateExclusion,
	                 other->compStateExclusion_Comp, other->compStateExclusion_Exclusion, other->n_compStateExclusion)) return false;

	return true;
}
