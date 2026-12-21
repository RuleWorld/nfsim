#ifdef __CDT_PARSER__
#define CLOCKS_PER_SEC
#endif


#include "NFcore.hh"
#include "compartment.hh"
#include "systemSnapshot.hh"

#include <math.h>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>
#include "../NFscheduler/NFstream.h"
#include "../NFscheduler/Scheduler.h"


using namespace std;
using namespace NFcore;

int System::NULL_EVENT_COUNTER = 0;

// Checked where the name becomes a file name, not when a System is built:
// a model's name comes from its file name and may hold "..", and a host that
// embeds NFsim never writes a file named for it.
void System::validateOutputName(const string &name)
{
	if (name.find("..") != string::npos || name.find("/") != string::npos ||
	    name.find("\\") != string::npos || name.find(":") != string::npos) {
		throw runtime_error("Path traversal detected in System name.");
	}
}


System::System(string name)
{
	this->name = name;
	this->a_tot = 0;
	current_time = 0;
	nextReaction = 0;
	this->useComplex = false;     // NETGEN -- is this needed?
	// NETGEN
	allComplexes.setSystem( this );
	allComplexes.setUseComplex( false );

	this->numberPerQuantityUnit = 0.0;
	this->hasSpeciesCompartmentPatternsFlag = false;
	this->hasSurfaceCompartmentFlag = false;

	this->outputGlobalFunctionValues=false;
	this->globalMoleculeLimit = 100000;
	this->outputMoleculeTypesFile=false;
	this->outputRxnFiringCountsFile=false;
	rxnIndexMap=0;
	useBinaryOutput=false;
	outputEventCounter=false;
	globalEventCounter=0;
	onTheFlyObservables=true;
	outputMoleculeTypesFile=false;
	outputRxnFiringCountsFile=false;
	universalTraversalLimit=-1;
	ds=0;
	selector = 0;
	csvFormat = false;
	anyRxnTagged = false;
	max_cpu_time = -1;
	savedSnapshot = 0;
	hasTimeDependentFunctions = false;
	energyFunction = 0;
}


System::System(string name, bool useComplex)
{
	this->name = name;
	this->a_tot = 0;
	current_time = 0;
	nextReaction = 0;

	this->useComplex = useComplex;    // NETGEN -- is this needed?
	// NETGEN
	allComplexes.setSystem( this );
	allComplexes.setUseComplex( useComplex );

	this->numberPerQuantityUnit = 0.0;
	this->hasSpeciesCompartmentPatternsFlag = false;
	this->hasSurfaceCompartmentFlag = false;

	this->outputGlobalFunctionValues=false;
	this->globalMoleculeLimit = 100000;
	this->outputMoleculeTypesFile=false;
	this->outputRxnFiringCountsFile=false;

	rxnIndexMap=0;
	useBinaryOutput=false;
	onTheFlyObservables=true;
	outputEventCounter=false;
	globalEventCounter=0;
	universalTraversalLimit=-1;
	outputMoleculeTypesFile=false;
	outputRxnFiringCountsFile=false;
	ds=0;
	selector = 0;
	csvFormat = false;
	anyRxnTagged = false;
	max_cpu_time = -1;
	savedSnapshot = 0;
	hasTimeDependentFunctions = false;
	energyFunction = 0;
}

System::System(string name, bool useComplex, int globalMoleculeLimit)
{
	this->name = name;
	this->a_tot = 0;
	current_time = 0;
	nextReaction = 0;
	this->useComplex = useComplex;  // NETGEN -- is this needed?
	// NETGEN
	allComplexes.setSystem( this );
	allComplexes.setUseComplex( useComplex );

	this->numberPerQuantityUnit = 0.0;
	this->hasSpeciesCompartmentPatternsFlag = false;
	this->hasSurfaceCompartmentFlag = false;

	this->globalMoleculeLimit=globalMoleculeLimit;
	this->outputGlobalFunctionValues=false;
	this->outputMoleculeTypesFile=false;
	this->outputRxnFiringCountsFile=false;

	rxnIndexMap=0;
	useBinaryOutput=false;
	outputEventCounter=false;
	globalEventCounter=0;
	onTheFlyObservables=true;
	outputMoleculeTypesFile=false;
	outputRxnFiringCountsFile=false;
	universalTraversalLimit=-1;
	ds=0;
	selector = 0;
	csvFormat = false;
	anyRxnTagged = false;
	max_cpu_time = -1;
	savedSnapshot = 0;
	hasTimeDependentFunctions = false;
	energyFunction = 0;
}



System::~System()
{
	if(ds!=0) delete ds;

	if(selector!=0) delete selector;

	if(energyFunction!=0) delete energyFunction;

	//Delete the rxnIndexMap array
	if(rxnIndexMap!=NULL) {
		unsigned int n_rxns = allReactions.size();
		for(unsigned int r=0; r<n_rxns; r++)
			if(rxnIndexMap[r]!=NULL) { delete [] rxnIndexMap[r]; }
		delete [] rxnIndexMap;
	}

	//Need to delete reactions
	ReactionClass *r;
	while(allReactions.size()>0)
	{
		r = allReactions.back();
		allReactions.pop_back();
		delete r;
	}

	//Delete all observables of this type that exist
	Observable *o;
	while(obsToOutput.size()>0)
	{
		o = obsToOutput.back();
		obsToOutput.pop_back();
		delete o;
	}


	//Delete all MoleculeTypes (which deletes all molecules and templates)
	MoleculeType *s;
	while(allMoleculeTypes.size()>0)
	{
		s = allMoleculeTypes.back();
		allMoleculeTypes.pop_back();
		delete s;
	}


	//Delete all the complexes
	/* Complexes are managed by ComplexList now
	Complex *c;
	while(allComplexes.size()>0)
	{
		c = allComplexes.back();
		allComplexes.pop_back();
		delete c;
	}
    */

	// Delete all compartments
	for (map<string, Compartment*>::iterator compIter = compartments.begin(); compIter != compartments.end(); ++compIter) {
		delete compIter->second;
	}
	compartments.clear();

	GlobalFunction *gf;
	while(this->globalFunctions.size()>0)
	{
		gf = globalFunctions.back();
		globalFunctions.pop_back();
		delete gf;
	}

	LocalFunction *lf;
	while(this->localFunctions.size()>0)
	{
		lf = localFunctions.back();
		localFunctions.pop_back();
		delete lf;
	}

	CompositeFunction *cf;
	while(this->compositeFunctions.size()>0)
	{
		cf = compositeFunctions.back();
		compositeFunctions.pop_back();
		delete cf;
	}


	nextReaction = 0;


	//Need to delete reactions
	Outputter *op;
	while(allOutputters.size()>0)
	{
		op = allOutputters.back();
		allOutputters.pop_back();
		delete op;
	}

	//Close our connections to output files
	outputFileStream.close();

	propensityDumpStream.close();

	if (savedSnapshot != 0) {
		delete savedSnapshot;
	}
}

void System::setUsingComplex(bool val)
{
	// Issue #49: When auto-enabling complex bookkeeping for Species observables,
	// we need to ensure it's properly initialized throughout the system, not just
	// a flag flip.
	useComplex = val;
	allComplexes.setUseComplex(val);
	
	// If enabling complex bookkeeping, retroactively assign complex IDs to all
	// existing molecules that don't have them yet (those created before complex
	// bookkeeping was enabled will have ID_complex = -1)
	if (val) {
		for (unsigned int mt = 0; mt < allMoleculeTypes.size(); ++mt) {
			MoleculeType * molType = allMoleculeTypes.at(mt);
			int numMols = molType->getMoleculeCount();
			for (int m = 0; m < numMols; ++m) {
				Molecule * mol = molType->getMolecule(m);
				// If molecule doesn't have a complex ID assigned yet, assign one
				if (mol->getComplexID() == -1) {
					int complexID = allComplexes.createComplex(mol);
					mol->setComplexID(complexID);
				}
			}
		}
	}
}

void System::setCurrentTime(double time)
{
	current_time = time;
	invalidateStepToCache();
}

void System::setOutputToBinary()
{
	this->useBinaryOutput = true;
	if(outputFileStream.is_open()) {
		outputFileStream.close();
		cerr<<"Error!! You are trying to switch the output of this system to Binary, but\n";
		cerr<<"you already have an open file stream that is not binary!  The results are\n";
		cerr<<"therefore unpredictable.  It would be better if you fix this problem first.\n";
		cerr<<"This problem is caused when you call 'setOutputToBinary()' after you call\n";
		cerr<<"registerOutputFileLocation().\n";
		cerr<<"So I'm just going to stop now."<<endl;
		exit(1);
	}
}

void System::turnOff_OnTheFlyObs() {
	this->onTheFlyObservables=false;
	for(rxnIter = allReactions.begin(); rxnIter != allReactions.end(); rxnIter++ )
		(*rxnIter)->turnOff_OnTheFlyObs();
}

int System::getNumOfSpeciesObs() const {
	return (int)speciesObservables.size();
}
Observable * System::getSpeciesObs(int index) const
{
	return speciesObservables.at(index);
}


void System::registerOutputFileLocation(const string& filename)
{
	if(outputFileStream.is_open()) { outputFileStream.close(); }
	if(useBinaryOutput) {
		outputFileStream.open((filename).c_str(), ios_base::out | ios_base::binary | ios_base::trunc);

		if(!outputFileStream.is_open()) {
			cerr<<"Error in System!  cannot open output stream to file "<<filename<<". "<<endl;
			cerr<<"quitting."<<endl;
			exit(1);
		}

		//ios_base::out -- Set for output only
		//ios_base::binary --  Set output to binary
		//ios_base::trunc --  Truncate the file - that is overwrite anything that was already there

		//Also, output a header file to keep track of the number
		NFstream headerFile;
		int tabCount=0;
		headerFile.open((filename+".head").c_str());
		headerFile<<"#\tTime"; tabCount++;
		// the observables in the order outputAllObservableCounts() writes them
		for(obsIter = obsToOutput.begin(); obsIter != obsToOutput.end(); obsIter++) {
			headerFile<<"\t"<<(*obsIter)->getName();
			tabCount++;
		}
		if(outputGlobalFunctionValues)
			for( functionIter = globalFunctions.begin(); functionIter != globalFunctions.end(); functionIter++ ) {
				headerFile<<"\t"<<(*functionIter)->getNiceName();
				tabCount++;
			}
		if(outputEventCounter)  headerFile<<"\tEventCounter";
		headerFile<<endl;
		for(int t=0; t<tabCount; t++) headerFile<<"\t";
		headerFile.close();

	} else {
		outputFileStream.open(filename.c_str());

		if(!outputFileStream.is_open()) {
			cerr<<"Error in System!  cannot open output stream to file "<<filename<<". "<<endl;
			cerr<<"quitting."<<endl;
			exit(1);
		}

		outputFileStream.setf(ios::scientific);
		outputFileStream.precision(8);
	}

}

/*
 * Print reaction info if -rlog flag is given
 * Note reactions can be tagged in BioNetGen or PySB or from the command line using the rtag flag
 * @author: Rasi Subramaniam
 */
void System::registerReactionFileLocation(const string& filename)
{
	if (reactionOutputFileStream.is_open()) { reactionOutputFileStream.close(); }
	reactionOutputFileStream.open(filename.c_str());

	if(!reactionOutputFileStream.is_open()) {
		cerr<<"Error in System!  cannot open output stream to file "<<filename<<". "<<endl;
		cerr<<"quitting."<<endl;
		exit(1);
	}

	reactionOutputFileStream.setf(ios::fixed);
	reactionOutputFileStream.precision(6);
	// AS2023 - enable event tracking
	setReactionTrackingStatus(true);
}

void System::registerMoleculeTypeFileLocation(const string& filename) {
	if (moleculeTypeFileStream.is_open()) { moleculeTypeFileStream.close(); }
	moleculeTypeFileStream.open(filename.c_str());

	if(!moleculeTypeFileStream.is_open()) {
		cerr<<"Error in System!  cannot open output stream to file "<<filename<<". "<<endl;
		cerr<<"quitting."<<endl;
		exit(1);
	}

	moleculeTypeFileStream.setf(ios::dec);
	moleculeTypeFileStream.precision(2);
	// print header for file
	moleculeTypeFileStream << "mol_type_id" << "\t" << "mol_type" << '\n';
}

void System::registerRxnListFileLocation(const string& filename) {
	if (rxnListFileStream.is_open()) { rxnListFileStream.close(); }
	rxnListFileStream.open(filename.c_str());

	if(!rxnListFileStream.is_open()) {
		cerr<<"Error in System!  cannot open output stream to file "<<filename<<". "<<endl;
		cerr<<"quitting."<<endl;
		exit(1);
	}

	rxnListFileStream.setf(ios::dec);
	rxnListFileStream.precision(2);
	// print header for file
	rxnListFileStream <<
			"rxn" << "\t" <<
			"n_firings" << "\t" <<
			"name" << endl;
}

void System::registerConnectedRxnFileLocation(const string& filename)
{
	if (connectedRxnFileStream.is_open()) { connectedRxnFileStream.close(); }
	connectedRxnFileStream.open(filename.c_str());

	if(!connectedRxnFileStream.is_open()) {
		cerr<<"Error in System!  cannot open output stream to file "<<filename<<". "<<endl;
		cerr<<"quitting."<<endl;
		exit(1);
	}

	connectedRxnFileStream.setf(ios::scientific);
	connectedRxnFileStream.precision(8);
	// print header for file
	connectedRxnFileStream <<
			"line" << "\t" <<
			"rxn" << "\t" <<
			"mol" << "\t" <<
			"mol_id" << "\t" <<
			"con_rxn" << "\t" <<
			"old_a" << "\t" <<
			"new_a" <<
			endl;
}

void System::registerListOfConnectedRxnFileLocation(const string& filename)
{
	if (connectedRxnListFileStream.is_open()) { connectedRxnListFileStream.close(); }
	connectedRxnListFileStream.open(filename.c_str());

	if(!connectedRxnListFileStream.is_open()) {
		cerr<<"Error in System!  cannot open output stream to file "<<filename<<". "<<endl;
		cerr<<"quitting."<<endl;
		exit(1);
	}

	connectedRxnListFileStream.setf(ios::scientific);
	connectedRxnListFileStream.precision(8);
	// print header for file
	connectedRxnListFileStream <<
			"rxn_id" << "\t" <<
			"rxn_name" << "\t" <<
			"connected_rxn_id" << "\t" <<
			"con_rxn_name" <<
			endl;
}


void System::tagReaction(unsigned int rID) {

	if(rID<0 || rID>=this->allReactions.size() ) {
		cerr<<"!!! Error when trying to tag reaction with reaction ID "<<rID<<endl;
		cerr<<"!!! Reaction with that ID does not exist."<<endl;
		cerr<<"!!! quitting now."<<endl;
		exit(1);
	}
	allReactions.at(rID)->tag();


}


void System::addObservableForOutput(Observable *o) {
	o->setSystem(this);
	if(o->countsPerComplex())
		this->speciesObservables.push_back(o);
	this->obsToOutput.push_back(o);
}


int System::addMoleculeType(MoleculeType *MoleculeType)
{
	allMoleculeTypes.push_back(MoleculeType);
	return (allMoleculeTypes.size()-1);
}


void System::addReaction(ReactionClass *reaction)
{
	if(this->universalTraversalLimit>0)
		reaction->setTraversalLimit(universalTraversalLimit);

	reaction->init();
	allReactions.push_back(reaction);
}

void System::addNecessaryUpdateReaction(ReactionClass *reaction)
{
	reaction->init();
	allReactions.push_back(reaction);
	necessaryUpdateRxns.push_back(reaction);
}

bool System::needsWholeComplexTraversal() const {
	for (unsigned int r=0; r<allReactions.size(); r++) {
		if (allReactions[r]->hasDisjointReactantPattern() ||
				allReactions[r]->hasMoveConnectedTransform())
			return true;
	}
	// Molecules observables are updated only for product molecules. Species
	// observables are evaluated on whole product complexes, and reactant
	// filters when a rule fires, so neither needs the traversal.
	for (unsigned int m=0; m<allMoleculeTypes.size(); m++) {
		MoleculeType *mt = allMoleculeTypes[m];
		for (int o=0; o<mt->getNumOfMolObs(); o++) {
			int n = 0;
			TemplateMolecule **tmList = 0;
			mt->getMolObs(o)->getTemplateMoleculeList(n, tmList);
			for (int t=0; t<n; t++) {
				if (tmList[t]->getN_connectedTo() > 0) return true;
			}
		}
	}
	return false;
}

void System::setUniversalTraversalLimit(int utl) {
	this->universalTraversalLimit = utl;
	for(rxnIter = allReactions.begin(); rxnIter != allReactions.end(); rxnIter++ )
		(*rxnIter)->setTraversalLimit(utl);

}



void System::addOutputter(Outputter *op) {
	this->allOutputters.push_back(op);
	op->outputHeader();
}
void System::dumpOutputters() {
	for(unsigned int i=0; i<allOutputters.size(); i++) {
		allOutputters.at(i)->output();
	}
}


void System::setDumpOutputter(DumpSystem *ds) {
	this->ds=ds;
}
void System::tryToDump() {
	if(ds!=0)
		ds->tryToDump(this->current_time);
}



bool System::addGlobalFunction(GlobalFunction *gf)
{
	for( functionIter = globalFunctions.begin(); functionIter != globalFunctions.end(); functionIter++ )
	  	if(gf->getName()==(*functionIter)->getName()) return false;
	this->globalFunctions.push_back(gf);
	return true;
}


ReactionClass * System::getReactionByName(string rName)
{
	for(rxnIter = allReactions.begin(); rxnIter != allReactions.end(); rxnIter++ )
	{
		//(*molTypeIter)->printDetails(); //<<endl;
		if((*rxnIter)->getName()==rName)
		{
			return (*rxnIter);
		}
	}
	return 0;
	cerr<<"!!! warning !!! cannot find reaction type name '"<< rName << "' in System: '"<<this->name<<"'"<<endl;
	exit(1);
}



MoleculeType * System::getMoleculeTypeByName(string mName)
{
	for( molTypeIter = allMoleculeTypes.begin(); molTypeIter != allMoleculeTypes.end(); molTypeIter++ )
	{
		//(*molTypeIter)->printDetails(); //<<endl;
		if((*molTypeIter)->getName()==mName)
		{
			return (*molTypeIter);
		}
	}
	throw std::runtime_error("!!! warning !!! cannot find molecule type name '" + mName + "' in System: '" + this->name + "'");
}


Molecule * System::getMoleculeByUid(int uid)
{
	// AS2023 - we normally want warnings to be on
	return this->getMoleculeByUid(uid, true);
}
// AS2023 - alternative call sig to turn off warnings if we want to
Molecule * System::getMoleculeByUid(int uid, bool warn)
{
	for( molTypeIter = allMoleculeTypes.begin(); molTypeIter != allMoleculeTypes.end(); molTypeIter++ )
	{
		//(*molTypeIter)->printDetails(); //<<endl;
		for(int m=0; m<(*molTypeIter)->getMoleculeCount(); m++)
		{
				if( (*molTypeIter)->getMolecule(m)->getUniqueID() == uid)
					return (*molTypeIter)->getMolecule(m);
		}
	}
	if (warn) {
		cerr<<"!!! warning !!! cannot find active molecule with unique ID '"<< uid << "' in System: '"<<this->name<<"'"<<endl;
	}	
	return 0;
}

int System::getNumOfMolecules()
{
	int sum=0;
	for( molTypeIter = allMoleculeTypes.begin(); molTypeIter != allMoleculeTypes.end(); molTypeIter++ )
		sum+=(*molTypeIter)->getMoleculeCount();
	return sum;
}


Compartment * System::getCompartment(string id) const
{
	map<string, Compartment*>::const_iterator it = compartments.find(id);
	if (it != compartments.end()) return it->second;
	return NULL;
}

Compartment * System::getInsideCompartment(Compartment *surface) const
{
	if (surface == NULL) return NULL;
	Compartment *inside = NULL;
	for (map<string, Compartment*>::const_iterator it = compartments.begin();
			it != compartments.end(); ++it) {
		Compartment *c = it->second;
		if (c != NULL && c->getParent() == surface && c->getSpatialDimensions() == 3) {
			if (inside != NULL) return NULL;
			inside = c;
		}
	}
	return inside;
}

bool System::hasStaticUnitSizedCompartments() const {
	if (numberPerQuantityUnit > 0.0 && numberPerQuantityUnit != 1.0) return false;
	for (map<string, Compartment*>::const_iterator it = compartments.begin(); it != compartments.end(); ++it) {
		const Compartment *compartment = it->second;
		if (compartment == NULL || compartment->getSize() != 1.0 ||
			!compartment->getSizeParameterName().empty()) return false;
	}
	return true;
}

void System::addCompartment(Compartment* comp)
{
	if (comp == NULL) return;
	compartments[comp->getId()] = comp;
	if (comp->getSpatialDimensions() == 2) hasSurfaceCompartmentFlag = true;
}

Compartment * System::getDefaultCompartment() const
{
	// For now, if there's only one compartment, treat it as the default
	if (compartments.size() == 1) {
		return compartments.begin()->second;
	}
	return NULL;
}



int System::getMolObsCount(int moleculeTypeIndex, int observableIndex) const
{
	return allMoleculeTypes.at(moleculeTypeIndex)->getMolObsCount(observableIndex);
}






//When you are ready to run the simulation (meaning that all moleculeTypes
//all molecules, and all reactions have been created and registered with
//the system) call this function to populate all the reactant lists and
//observables.
void System::prepareForSimulation()
{
	invalidateStepToCache();
	if (selector != 0) {
		delete selector;
		selector = 0;
	}
	if (rxnIndexMap != NULL) {
		unsigned int n_rxns = allReactions.size();
		for (unsigned int r = 0; r < n_rxns; r++) {
			if (rxnIndexMap[r] != NULL) { delete [] rxnIndexMap[r]; }
		}
		delete [] rxnIndexMap;
		rxnIndexMap = 0;
	}

	this->selector = new DirectSelector(allReactions, this);

	cout<<"preparing simulation..."<<endl;
	//Note!!  : the order of preparing the system matters!  You have to prepare
	//some things before others, because certain things require other

  	//First, we have to prep all the functions...
  	for( functionIter = globalFunctions.begin(); functionIter != globalFunctions.end(); functionIter++ )
  		(*functionIter)->prepareForSimulation(this);

  	//cout<<"here 1..."<<endl;

	unsigned int n_lfuncs = localFunctions.size();
	for(unsigned int f=0; f<n_lfuncs; f++)
  		localFunctions.at(f)->prepareForSimulation(this);

  	//cout<<"here 2..."<<endl;

	unsigned int n_cfuncs = compositeFunctions.size();
	for(unsigned int f=0; f<n_cfuncs; f++)
  		compositeFunctions.at(f)->prepareForSimulation(this);

	// The molecule types whose type-II functions include one read with complex
	// scope. Reading the XML set that scope, and each local function registered
	// the types it counts when it was made.
	// The molecule types that carry the value of such a function (its type-I
	// molecule types, a composite rate law's included) are flagged by type ID.
	complexScopedTypeIIMoleculeTypes.clear();
	carriesComplexScopedFunction.assign(allMoleculeTypes.size(), 0);
	for (unsigned int m = 0; m < allMoleculeTypes.size(); m++) {
		MoleculeType *mt = allMoleculeTypes.at(m);
		for (int i = 0; i < mt->getNumOfTypeIIFunctions(); i++) {
			if (mt->getTypeIILocalFunction(i)->getEvaluateComplexScope()) {
				complexScopedTypeIIMoleculeTypes.push_back(mt);
				break;
			}
		}
		for (int i = 0; i < mt->getNumOfTypeIFunctions(); i++) {
			if (mt->getTypeILocalFunction(i)->getEvaluateComplexScope()) {
				carriesComplexScopedFunction.at(m) = 1;
				break;
			}
		}
	}

  	//cout<<"here 3..."<<endl;
    //this->printAllFunctions();

  	// now we prepare all reactions
	unsigned int n_rxns = allReactions.size();
	rxnIndexMap = new int * [n_rxns];
	for(unsigned int r=0; r<n_rxns; r++)
  	{

		rxnIndexMap[r] = new int[allReactions.at(r)->getNumOfReactants()];
  		allReactions.at(r)->setRxnId(r);
  	}

  	// Infer connected reactions if asked to do so from command line
  	// Arvind Rasi Subramaniam
  	if (connectivityFlag) {
		// resize connected reactions map and intialize to false
		 connectedReactions = vector <vector <bool> > (n_rxns,
				vector <bool> (n_rxns, false));
		  for(unsigned int r=0; r<n_rxns; r++)
		  {
			// Arvind Rasi Subramaniam
			allReactions.at(r)->identifyConnectedReactions();
			if ((r + 1) % 10 == 0) {
				cout << "Connectivity inferred for " << r + 1 << " reactions."
						<< endl;
			}
			// prepare the connected reaction map for quick lookup
			for (int r2 = 0; r2 < allReactions.at(r)->getNumConnectedRxns();
					r2++) {
				int rxn2_id =
						allReactions.at(r)->getconnectedRxn(r2)->getRxnId();
				connectedReactions[r][rxn2_id] = true;
			}
			  // print connected reactions if given the switch
			if (!this->getPrintConnected()) continue;
			for (int r2 = 0; r2 < allReactions.at(r)->getNumConnectedRxns();
					r2++) {
				this->getConnectedRxnListFileStream() << r << "\t"
						<< allReactions.at(r)->getName() << "\t" // << r << "\t"
						<< allReactions.at(r)->getconnectedRxn(r2)->getRxnId()
						<< "\t"
						<< allReactions.at(r)->getconnectedRxn(r2)->getName()
						<< endl;
			}
		  }
  	}

	
  	//cout<<"here 4..."<<endl;

	//This means we aren't going to add any more molecules to the system, so prep the rxns
	for(rxnIter = allReactions.begin(); rxnIter != allReactions.end(); rxnIter++ )
		(*rxnIter)->prepareForSimulation();

	//cout<<"here 5..."<<endl;

	//If there are local functions to be had, make sure we set up those local function lists in the molecules
	//before we try to add molecules to reactant lists
	if(this->localFunctions.size()>0) {
	  	for( molTypeIter = allMoleculeTypes.begin(); molTypeIter != allMoleculeTypes.end(); molTypeIter++ )
	  		(*molTypeIter)->setUpLocalFunctionListForMolecules();
	}

	//cout<<"here 6..."<<endl;


  	//prep each molecule type for the simulation
  	//
  	// Each molecule type counts its molecules into the observables one at a
  	// time, so every count but the last is of no state the system is in: no
  	// rate that reads an observable is computed from one. recompute_A_tot()
  	// below computes every rate from the counted state (issue #162).
  	beginDeferredFiringPropensityUpdates();
  	for( molTypeIter = allMoleculeTypes.begin(); molTypeIter != allMoleculeTypes.end(); molTypeIter++ ) {
  		(*molTypeIter)->prepareForSimulation();
  	}
  	dropDeferredFiringPropensityUpdates();


  	//cout<<"here 7..."<<endl;

  	//Add the complexes to Species observables
  	int match = 0;
  	for(obsIter = speciesObservables.begin(); obsIter != speciesObservables.end(); obsIter++)
  	  	(*obsIter)->clear();

  	// NETGEN -- this bit replaces the commented block below
  	Complex * complex;
  	allComplexes.resetComplexIter();
  	while(  (complex = allComplexes.nextComplex()) )
  	{
  		if( complex->isAlive() )
  		{
  			for(obsIter = speciesObservables.begin(); obsIter != speciesObservables.end(); obsIter++)
  			{
  				match = (*obsIter)->isObservable( complex );
  				for (int k=0; k<match; k++) (*obsIter)->straightAdd();
  			}
  		}
  	}
  	/*
  	for(complexIter = allComplexes.allComplexes.begin(); complexIter != allComplexes.end(); complexIter++) {
  		if((*complexIter)->isAlive()) {
  			for(obsIter = speciesObservables.begin(); obsIter != speciesObservables.end(); obsIter++) {
  				match = (*obsIter)->isObservable((*complexIter));
  				for(int k=0; k<match; k++) (*obsIter)->straightAdd();
  			}
  		}
  	}
  	*/

  	//cout<<"here 8..."<<endl;




	//cout<<"here 9..."<<endl;





  	//if(BASIC_MESSAGE) cout<<"preparing the system...\n";
  	//printIndexAndNames();


//  if(go!=NULL)
// 	{
//  		go->writeGroupKeyFile();
// 		go->writeOutputFileHeader();
// 	}



	//finally, create the next reaction selector

	//this->selector = new LogClassSelector(allReactions);

	this->evaluateAllLocalFunctions();
	this->resetGlobalLocalFunctionRefresh();  // bngsim
	this->refusePendingNegativeRateFactors();

	// Collect reactions whose propensity depends on per-complex reactant counts
	// so distant complex splits/joins can refresh them (#116 part 1).
	complexCountDependentReactions.clear();
	for (rxnIter = allReactions.begin(); rxnIter != allReactions.end(); ++rxnIter) {
		if ((*rxnIter)->hasContextPerComplexReactant()) {
			complexCountDependentReactions.push_back(*rxnIter);
		}
	}

  	recompute_A_tot();


	// AS2023 - We have prepared for simulation, if we are 
	// tracking reactions, we should setup the JSON
	if (this->getReactionTrackingStatus()) {
		// start the JSON and write some info about the simulation
		this->getReactionFileStream() <<
		  "{\n" <<
		  "  \"simulation\": {\n" <<
		  "    \"info\": {\n" <<
		  "      \"name\": \"" << this->getName() << "\",\n" <<
		  "      \"global_molecule_limit\": " << to_string(this->getGlobalMoleculeLimit()) << ",\n" <<
		//   "      \"obs_count\": \"" << to_string(this->getMolObsCount()) << "\",\n" <<
		  "      \"number_of_molecule_types\": " << to_string(this->getNumOfMoleculeTypes()) << ",\n" <<
		  "      \"number_of_molecules\": " << to_string(this->getNumOfMolecules()) << "\n" <<
		  "    },\n" <<
		  "    \"molecule_types\": [\n";
		
		// prepare all molecule types
		for(unsigned int mt=0; mt<allMoleculeTypes.size(); mt++) {
		    this->getReactionFileStream() <<
				"      {\n" <<
				"        \"name\": \"" + allMoleculeTypes.at(mt)->getName() + "\",\n" <<
				"        \"typeID\": " + to_string(allMoleculeTypes.at(mt)->getTypeID()) + ",\n" <<
				"        \"components\": [";
			//deal with components
			for (unsigned int mtci=0; mtci<allMoleculeTypes.at(mt)->getNumOfComponents(); mtci++) {
				// we enter every component and a list of states
				this->getReactionFileStream() << "\"" <<
					  allMoleculeTypes.at(mt)->getComponentName(mtci) << "\"";
				// deal with commas
				if (mtci!=allMoleculeTypes.at(mt)->getNumOfComponents()-1) {
					this->getReactionFileStream() << ",";
				}
			}
			//close components and start component states
			this->getReactionFileStream() << "],\n        \"componentStates\": [";
			//deal with components
			vector < vector < string > > comp_states = allMoleculeTypes.at(mt)->getPossibleCompStates();
			for (unsigned int mtci=0; mtci<allMoleculeTypes.at(mt)->getNumOfComponents(); mtci++) {
				// we enter every component and a list of states
				this->getReactionFileStream() << "[";
				for (unsigned int mtcpsi=0; mtcpsi<comp_states[mtci].size(); mtcpsi++) {
					this->getReactionFileStream() << "\"" << comp_states[mtci][mtcpsi];
					// deal with commas
					if (mtcpsi!=comp_states[mtci].size()-1) {
						this->getReactionFileStream() << "\",";
					} else {
						this->getReactionFileStream() << "\"";
					}
				}
				// deal with commas
				if (mtci!=allMoleculeTypes.at(mt)->getNumOfComponents()-1) {
					this->getReactionFileStream() << "],";
				} else {
					this->getReactionFileStream() << "]";
				}
			}
			//close component states
			this->getReactionFileStream() << "]\n      }";
			// deal with commas
			if (mt!=allMoleculeTypes.size()-1) {
				this->getReactionFileStream() << ",\n";
			} else {
				this->getReactionFileStream() << "\n";
			}
		}
		// close molecule types
		this->getReactionFileStream() <<
			"    ],\n";
		
		this->getReactionFileStream() << this->getSpeciesLog();
		
		// close initial state and open firings for later
		this->getReactionFileStream() <<
		  "    \"firings\": [\n";
	}
}


void System::update_A_tot(ReactionClass *r, double old_a, double new_a)
{
	a_tot = selector->update(r,old_a,new_a);

}

bool System::noteHeldFiringPropensityUpdate(ReactionClass *r)
{
	if (!r->getReadsObservable())
		return false;
	if (r->markDeferredFiringUpdate(deferredFiringUpdateGeneration))
		heldFiringReactions.push_back(r);
	return true;
}

void System::beginDeferredFiringPropensityUpdates()
{
	if (!hasObservableDependentReactions)
		return;
	heldFiringReactions.clear();
	++deferredFiringUpdateGeneration;
	deferringFiringPropensityUpdates = true;
}

void System::endDeferredFiringPropensityUpdates()
{
	if (!deferringFiringPropensityUpdates)
		return;
	/* Reset the guard first, so each update below reaches the selector. No
	 * held reaction's rate was computed in the window, so each still holds
	 * the propensity the selector has for it, which updateBatch() reads. */
	deferringFiringPropensityUpdates = false;
	a_tot = selector->updateBatch(heldFiringReactions);
	heldFiringReactions.clear();
}

void System::dropDeferredFiringPropensityUpdates()
{
	deferringFiringPropensityUpdates = false;
	heldFiringReactions.clear();
}

bool System::holdsComplexScopedFunctionCarrier(const list<Molecule *> &members) const
{
	for (list<Molecule *>::const_iterator m = members.begin(); m != members.end(); ++m) {
		const unsigned int id = static_cast<unsigned int>((*m)->getMoleculeType()->getTypeID());
		if (id < carriesComplexScopedFunction.size() && carriesComplexScopedFunction[id])
			return true;
	}
	return false;
}

void System::updateComplexCountDependentReactions()
{
	if (complexCountDependentReactions.empty() || selector == 0)
		return;
	for (unsigned int i = 0; i < complexCountDependentReactions.size(); ++i) {
		complexCountDependentReactions[i]->markContextReactantsMayShareComplexes();
	}
	a_tot = selector->updateBatch(complexCountDependentReactions);
}

void System::beginDeferredMembershipPropensityUpdates()
{
	deferredMembershipReactions.clear();
	deferredCompactPartnerPoolUpdates.clear();
	++deferredMembershipUpdateGeneration;
	deferringMembershipPropensityUpdates = true;
}

void System::deferMembershipPropensityUpdate(ReactionClass *r)
{
	if (r != 0 && r->markDeferredMembershipUpdate(
			deferredMembershipUpdateGeneration))
		deferredMembershipReactions.push_back(r);
}

void System::deferCompactPartnerPoolUpdate(
		CompactPartnerPool *pool, int oldPoolSize, int newPoolSize)
{
	if (!deferringMembershipPropensityUpdates || pool == 0 ||
			oldPoolSize == newPoolSize || !pool->supportsBatchUpdate())
		return;
	for (vector<DeferredCompactPartnerPoolUpdate>::iterator it =
			deferredCompactPartnerPoolUpdates.begin();
			it != deferredCompactPartnerPoolUpdates.end(); ++it) {
		if (it->pool == pool) {
			it->newPoolSize = newPoolSize;
			return;
		}
	}
	DeferredCompactPartnerPoolUpdate update;
	update.pool = pool;
	update.oldPoolSize = oldPoolSize;
	update.newPoolSize = newPoolSize;
	deferredCompactPartnerPoolUpdates.push_back(update);
}

void System::endDeferredMembershipPropensityUpdates()
{
	if (!deferringMembershipPropensityUpdates)
		return;
	/* Reset the guard before calling update_A_tot so any nested update follows
	 * the normal selector path. */
	deferringMembershipPropensityUpdates = false;
	a_tot = selector->updateBatch(deferredMembershipReactions);
	for (vector<DeferredCompactPartnerPoolUpdate>::const_iterator it =
			deferredCompactPartnerPoolUpdates.begin();
			it != deferredCompactPartnerPoolUpdates.end(); ++it) {
		a_tot = selector->updateCompactPartnerPoolBatch(
				it->pool->getRegisteredReactions(), it->oldPoolSize,
				it->newPoolSize, deferredMembershipUpdateGeneration);
	}
	deferredMembershipReactions.clear();
	deferredCompactPartnerPoolUpdates.clear();
}


double System::recompute_A_tot()
{
	clock_t profileStart = 0;
	if (isProfilingEnabled()) profileStart = clock();
	a_tot = selector->refactorPropensities();
	if (isProfilingEnabled())
		recordProfilePhase("propensity_refactor", clock() - profileStart);
	return a_tot;

}






/* select the next reaction, given a_tot has been calculated */
double System::getNextRxn()
{
	nextReaction = 0;
	clock_t profileStart = 0;
	if (isProfilingEnabled()) profileStart = clock();
	double x = selector->getNextReactionClass(nextReaction);
	if((int)x==-1) {
		this->printAllReactions();
		exit(1);
	}
	// The selector may have summed its total afresh while picking.
	a_tot = selector->getAtot();
	if (isProfilingEnabled())
		recordProfilePhase("reaction_selection", clock() - profileStart);
	return x;


}


/* main simulation loop */
double System::sim(double duration, long int sampleTimes)
{
	return sim(duration,sampleTimes,true);
}


/* main simulation loop */
double System::sim(double duration, long int sampleTimes, bool verbose)
{
	invalidateStepToCache();
	if (isProfilingEnabled()) resetProfiling();
	System::NULL_EVENT_COUNTER=0;
	cout.setf(ios::scientific);
	cout<<"simulating system for: "<<duration<<" second(s)."<<endl;
	if(verbose) cout<<"\n";

	//First, output the header for the output of this simulation
	//outputAllObservableNames();
	//this->printAllReactions();


	//////////////////////////////
	clock_t start,finish;
	double time;
	start = clock();
	//////////////////////////////


	//Determine when to sample and print out initial setup
	double dSampleTime = duration / sampleTimes;
	double curSampleTime=current_time;

	//Do this once at the beginning, so that we start on the right page
	refreshDirtyGlobalLocalFunctions();
	recompute_A_tot();
	checkFiniteAtot();

	double delta_t = 0; unsigned long long iteration = 0, stepIteration = 0;
	double end_time = current_time+duration;
	tryToDump();

	// AS2023 - depending on the tracking status we'll need a log string to build
	string logstr;
	bool logged = false;

	const bool readsTimeTables = !timeBreakpoints.empty();
	while(current_time<end_time)
	{
		//this->printAllObservableCounts(current_time);
		//2: Recompute a_tot for this time
		//cout<<" a_tot was : " << a_tot<<endl;
		//recompute_A_tot();
		//cout<<" a_tot (after recomputing) is : " << a_tot<<endl;

		//3: Select next reaction time (making sure we have something that can react)
		//   dt = -ln(rand) / a_tot;
		//Choose a random number on the OPEN interval (0,1) so that we never
		//have a dt=0 or a dt=infinity
		bool fires;
		double eventTime;
		if(readsTimeTables) {
			// A rate law reads a table indexed by time (#142): step across
			// the tables' breakpoints to the next firing, which leaves the
			// clock there, or at end_time if nothing fires first.  The output
			// below is still right for the earlier sample times: the state
			// changes only when a reaction fires, and functions are evaluated
			// at each sample time.
			fires = advanceTimeTables(end_time);
			eventTime = current_time;
		} else {
			// Any positive total can fire; a fixed threshold would be a rate in
			// the model's time unit (issue #123).
			a_tot = selector->getCheckedAtot();
			checkFiniteAtot();
			if(a_tot>0) delta_t = -log(rng_.random_open()) / a_tot;
			else { delta_t=0; current_time=end_time; }
			fires = delta_t!=0;
			eventTime = current_time+delta_t;
		}
		if(DEBUG) cout<<"   Determine dt : " << delta_t << endl;


		//Report everything up until the next step if we have to
		if(DEBUG) cout<<"  Current Sample Time: "<<curSampleTime<<endl;
		if(eventTime>=curSampleTime)
		{
			while(eventTime>=(curSampleTime))
			{
				if(curSampleTime>end_time) break;
					// Re-evaluate global functions depending on time so that they are accurate
					// for the output log
					unsigned int n_gfuncs = globalFunctions.size();
					for (unsigned int i=0; i<n_gfuncs; i++) {
						if (globalFunctions.at(i)->getCtrType() == "System") {
							FuncFactory::Eval(globalFunctions.at(i)->p);
						}
					}
				outputAllObservableCounts(curSampleTime,globalEventCounter);
				//outputGroupData(curSampleTime);
				curSampleTime+=dSampleTime;
			}
			if(verbose) {
			cout << "Sim time: " << (curSampleTime - dSampleTime);
			current_cpu_time = ((double) (clock() - start) / (double) CLOCKS_PER_SEC);
			cout << "\tCPU time (total): "
					<< current_cpu_time
					<< "s";
			cout << "\t events (step): " << stepIteration << endl;
			}
			stepIteration=0;
			recompute_A_tot();
			if ( max_cpu_time > 0 && current_cpu_time > max_cpu_time) {
				cout << "Max CPU time (" << max_cpu_time << ") reached, quitting." << endl;
				break;
			}
		}

		//cout<<"delta_t: " <<delta_t<<" atot: "<<a_tot<<endl;
		//Make sure we can react...
		if(!fires) break;

		// The next reaction falls past the end of this run.  Stop the clock at
		// end_time without firing it (issue #145): -ss would otherwise save it,
		// and the next RNF sim would start from its time.  Dropping the draw is
		// exact, because the waiting time is memoryless.
		if(eventTime > end_time) { current_time = end_time; break; }

		// Debug tracing is intentionally compile-time gated to avoid hot-loop I/O.
		if(DEBUG && verbose && iteration < 5) {
			cout << "=== SIM STEP DEBUG (iteration " << iteration << ") ===" << endl;
			cout << "a_tot = " << a_tot << endl;
			cout << "delta_t = " << delta_t << endl;
			cout << "Selecting reaction..." << endl;
		}

		//cout<<getObservableByName("Lig_free")->getCount()<<"/"<<getObservableByName("Lig_tot")->getCount()<<endl;
		//4: Select next reaction class based on smallest j,
		//   such that sum of a_j over all j >= r2*a_tot
		double randElement = getNextRxn();
		if(nextReaction == 0) {
			// The pick found nothing to fire: the total the waiting time was
			// drawn from was left over from rounding.  Let the time pass as a
			// null event and draw again from the selector's new total.
			current_time = eventTime;
			continue;
		}
		
		if(DEBUG && verbose && iteration < 5) {
			cout << "Selected: " << (nextReaction ? nextReaction->getName() : "NULL") << endl;
		}
		//cout<<endl<<endl<<endl<<"-----------------------------------------------"<<endl;

		//cout<<"Fire: "<<nextReaction->getName()<<" at time "<< current_time<<endl;
		//Output selected reaction for debugging
		//cout<<"\nFiring: "<< endl;
		//nextReaction->printFullDetails();
		//cout<<endl<<endl;

		//Increment time
		iteration++; stepIteration++;
		if(iteration % 10000 == 0) {
			if(verbose) cout << "Iteration: " << iteration << " Time: " << current_time << " a_tot: " << a_tot << endl;
		}
		globalEventCounter++;
		current_time = eventTime;

		// Recompute all propensities at each step to ensure time-dependent functions are updated correctly
		if (hasTimeDependentFunctions) {
			unsigned int n_rxns = allReactions.size();
			for(unsigned int r=0; r<n_rxns; r++) {
				allReactions.at(r)->update_a();
			}
			recompute_A_tot();
		}

		// AS2023 - if we got to here, we have a new event we haven't logged yet
		logged = false;
//		this->printAllReactions();
//		cout << "Current reaction: " << "\n";
//		nextReaction->printDetails();
//		this->getMoleculeType(2)->getMolecule(0)->printDetails();
		// AS2023 - if we are tracking events, this needs to be dealt with here
		if (this->getReactionTrackingStatus()) {
			if(DEBUG && verbose && iteration < 5) {
				cout << "Calling fire() with tracking..." << endl;
			}
			// AS2023 - getting the log for the event
			logstr += nextReaction->fire(randElement, true);
			if(DEBUG && verbose && iteration < 5) {
				cout << "Fire with tracking returned" << endl;
			}
			// AS2023 - only write if we have a positive value for
			// buffer size in events
			if (this->getLogBufferSize()>0) {
				// AS2023 - write if we have enough events stored in buffer
				if ( (globalEventCounter % this->getLogBufferSize()) == 0) {
					this->getReactionFileStream() << logstr;
					// AS2023 - empty out the buffer
					logstr = "";
					logged = true;
				}
			}
			
		} else {
			if(DEBUG && verbose && iteration < 5) {
				cout << "Calling fire()..." << endl;
			}
			nextReaction->fire(randElement);
			if(DEBUG && verbose && iteration < 5) {
				cout << "Fire returned" << endl;
			}
		}

		tryToDump();

	}
	if(curSampleTime-dSampleTime<(end_time-0.5*dSampleTime)) {
			// Re-evaluate global functions depending on time so that they are accurate
			unsigned int n_gfuncs = globalFunctions.size();
			for (unsigned int i=0; i<n_gfuncs; i++) {
				if (globalFunctions.at(i)->getCtrType() == "System") {
					FuncFactory::Eval(globalFunctions.at(i)->p);
				}
			}
		outputAllObservableCounts(curSampleTime,globalEventCounter);
	}
	// AS2023 - if we missed a firing log, write what we have
	if (!logged) {
		this->getReactionFileStream() << logstr;
		logstr = "";
	}
	// Write list of molecule_types and reactions along with reaction firing counts
	if (this->outputMoleculeTypesFile) {
		outputAllMoleculeTypes();
	}
	if (this->outputRxnFiringCountsFile) {
		outputAllRxnFiringCounts();
	}

	finish = clock();
    time = (double(finish)-double(start))/CLOCKS_PER_SEC;
    if(verbose) cout<<"\n";
    cout<<"   You just simulated "<< iteration <<" reactions in "<< time << "s\n";
    cout<<"   ( "<<((double)iteration)/time<<" reactions/sec, ";
    cout<<(time/((double)iteration))<<" CPU seconds/event )"<< endl;
    cout<<"   Null events: "<< System::NULL_EVENT_COUNTER;
    cout<<"   ("<<(time)/((double)iteration-(double)System::NULL_EVENT_COUNTER)<<" CPU seconds/non-null event )"<< endl;

	// AS2023 - if we were tracking reactions, we should close the 
	// JSON file. We close the firing array, then the simulation 
	// level and finally the top level
	if (this->getReactionTrackingStatus()) {
		this->getReactionFileStream() <<
		"\n    ]\n" <<
        "  }\n" <<
		"}\n";
	}
	cout.unsetf(ios::scientific);
	return current_time;
}

/* Tables indexed by time (#142).  A table changes its value at its
 * breakpoints whether or not anything fires, so a waiting time drawn from the
 * propensities before a breakpoint is no draw for the time after it.  The loops
 * below call advanceTimeTables() when a rate law reads such a table. */

double System::nextTimeBreakpoint(double t) const
{
	vector<double>::const_iterator it =
		std::upper_bound(timeBreakpoints.begin(), timeBreakpoints.end(), t);
	return it == timeBreakpoints.end() ? std::numeric_limits<double>::infinity() : *it;
}

namespace {

/* One panel of the integral of a propensity that moves with the clock.  The
 * propensity is read at the five Gauss-Lobatto nodes on [0, 1], and the
 * quartic through them is integrated, which is exact to degree 7.  Its
 * difference from Simpson's rule on nodes 0, 1/2 and 1 is Simpson's error, and
 * a sixteenth of that, Simpson's error on the two halves, is what the panel's
 * length is controlled to. */
const int panelNodes = 5;

double panelNode(int q)
{
	static const double off = 0.5 * std::sqrt(3.0 / 7.0);
	static const double node[panelNodes] = { 0.0, 0.5 - off, 0.5, 0.5 + off, 1.0 };
	return node[q];
}

double lobatto(const double *v)
{
	return (v[0] + v[4]) / 20.0 + (v[1] + v[3]) * 49.0 / 180.0 + v[2] * 16.0 / 45.0;
}

double simpson(const double *v)
{
	return (v[0] + 4.0 * v[2] + v[4]) / 6.0;
}

/* The monomial coefficients of the quartic through the node values v, by
 * Newton's divided differences. */
void fitQuartic(const double *v, double *c)
{
	double d[panelNodes];
	for (int i = 0; i < panelNodes; i++) d[i] = v[i];
	for (int k = 1; k < panelNodes; k++)
		for (int i = panelNodes - 1; i >= k; i--)
			d[i] = (d[i] - d[i-1]) / (panelNode(i) - panelNode(i-k));
	for (int j = 0; j < panelNodes; j++) c[j] = 0.0;
	c[0] = d[panelNodes-1];
	for (int k = panelNodes - 2; k >= 0; k--) {
		for (int j = panelNodes - 1; j >= 1; j--) c[j] = c[j-1] - panelNode(k) * c[j];
		c[0] = d[k] - panelNode(k) * c[0];
	}
}

double quarticValue(const double *c, double th)
{
	double acc = 0.0;
	for (int k = panelNodes - 1; k >= 0; k--) acc = acc * th + c[k];
	return acc;
}

/* The integral of the quartic from 0 to th. */
double quarticIntegral(const double *c, double th)
{
	double acc = 0.0;
	for (int k = panelNodes - 1; k >= 0; k--) acc = acc * th + c[k] / (k + 1);
	return th * acc;
}

} // namespace

double System::timeTablePanelCap(double t, double nextBreak) const
{
	// The span from t to the next breakpoint lies inside or outside each linear
	// table's ramp, since a ramp's ends are breakpoints too.  Outside every ramp
	// the tables hold their values, and the propensities are constant between
	// firings.  Inside one, no panel is longer than a thousandth of the shortest
	// ramp across it: a rate law can read the same at every node of a longer
	// panel and still not between them.  A feature of the rate law narrower
	// than that (a pulse such as if(abs(tfun-c)<w,k,0)) can still be missed.
	double cap = std::numeric_limits<double>::infinity();
	for (size_t i = 0; i < linearTimeRamps.size(); i++) {
		if (linearTimeRamps[i].first <= t && nextBreak <= linearTimeRamps[i].second)
			cap = std::min(cap, (linearTimeRamps[i].second - linearTimeRamps[i].first) / 1000.0);
	}
	return cap;
}

double System::timeTablePropensityAt(double t)
{
	current_time = t;
	return recompute_A_tot();
}

double System::nextTimeTableFiring(double &hazardLeft, double tLim, double readEnd, double hmax)
{
	// Where a linear table ramps, the state is fixed between firings, so the
	// total propensity moves with the clock alone, and the next firing is where
	// its integral from the current time reaches an Exp(1) draw (the
	// time-change theorem).  Returns that time if it is no later than tLim, and
	// leaves the clock there with every propensity read there.  Otherwise
	// returns +inf, leaves the clock at tLim, and takes the integral to tLim
	// off hazardLeft.  No propensity is read later than readEnd, so a step
	// table that jumps on the breakpoint ending the span is read on the side
	// the span integrates.
	//
	// A firing time is off by far less than the spread of the draw that places
	// it.
	const double rtol = 1e-6;
	const double atol = 1e-7;
	// A panel at the floor that still fails the error test is a jump in a rate
	// law that reads a table (if(tfun > 5, k, 0) where the ramp passes 5): no
	// panel resolves it, and one a few ulps long crosses it with an error of
	// that order.  It is accepted a bounded number of times in a row; past that
	// the rate is singular, not discontinuous, and the run stops.  So does one
	// that makes no headway, panel after panel a few ulps long.
	const int maxFloorPanels = 100;
	const long maxTinyPanels = 1000000;

	double t = current_time;
	double hazard = 0.0;
	double h = timeTablePanel > 0.0 ? std::min(timeTablePanel, hmax) : hmax;
	int floorPanels = 0;
	long tinyPanels = 0;
	double av[panelNodes];
	double c[panelNodes];
	av[0] = a_tot;
	while (t < tLim) {
		// A few dozen ulps of t, so t + h always moves t.
		const double hmin = 64.0 * std::numeric_limits<double>::epsilon() * std::max(1.0, std::fabs(t));
		h = std::max(h, hmin);
		double hh, s1, hNext;
		while (true) {
			const bool toLim = h >= tLim - t;
			s1 = toLim ? tLim : t + h;
			hh = s1 - t;
			for (int q = 1; q < panelNodes - 1; q++)
				av[q] = timeTablePropensityAt(std::min(t + panelNode(q) * hh, readEnd));
			av[panelNodes-1] = timeTablePropensityAt(std::min(s1, readEnd));
			const double lob = hh * lobatto(av);
			double err = std::fabs(lob - hh * simpson(av)) / 16.0 / (atol + rtol * std::fabs(lob));
			const bool finite = err <= 1e10; // false for NaN too
			if (!finite) err = 1e10;
			const double fac = err > 0.0 ? std::min(5.0, std::max(0.2, 0.9 * std::pow(err, -0.2))) : 5.0;
			const bool atFloor = hh <= hmin && finite;
			if (err <= 1.0 || (atFloor && floorPanels < maxFloorPanels)) {
				floorPanels = err <= 1.0 ? 0 : floorPanels + 1;
				hNext = std::min(hmax, toLim ? std::max(h, hh * fac) : hh * fac);
				break;
			}
			if (hh <= hmin) {
				cerr << std::setprecision(17) << "Error!! A rate law that reads a table function of time cannot be integrated past t="
				     << t << ": ";
				if (finite) cerr << maxFloorPanels << " panels in a row of length " << hmin << " failed the error test";
				else cerr << "its propensity is not finite within " << hmin << " of there";
				cerr << ", so the rate is singular there." << endl;
				exit(1);
			}
			h = std::max(hh * fac, hmin);
		}
		if (hh <= 2.0 * hmin && hh < tLim - t) {
			if (++tinyPanels > maxTinyPanels) {
				cerr << std::setprecision(17) << "Error!! A rate law that reads a table function of time makes no headway at t="
				     << t << ": " << maxTinyPanels << " panels in a row shorter than " << 2.0 * hmin
				     << ", so the rate is singular there." << endl;
				exit(1);
			}
		} else {
			tinyPanels = 0;
		}

		fitQuartic(av, c);
		const double span = hh * quarticIntegral(c, 1.0);
		if (hazard + span >= hazardLeft) {
			// The draw is reached inside this panel: solve for theta by Newton's
			// method, kept inside a shrinking bracket (bisecting when a step
			// leaves it).
			const double need = hazardLeft - hazard;
			double lo = 0.0, hi = 1.0;
			double th = need / span;
			if (!(th > lo && th < hi)) th = 0.5; // NaN too
			double thFire = hi;
			for (int it = 0; it < 100; it++) {
				const double g = hh * quarticIntegral(c, th) - need;
				if (std::fabs(g) <= 1e-15 * std::max(1.0, hazardLeft)) { thFire = th; break; }
				if (g > 0.0) hi = th; else lo = th;
				thFire = hi;
				if (hi - lo <= 1e-15) break;
				const double dg = hh * quarticValue(c, th);
				// The next Newton step is below theta's resolution.
				if (dg > 0.0 && std::fabs(g) <= 1e-14 * dg) { thFire = th; break; }
				double nt = dg > 0.0 ? th - g / dg : 0.5 * (lo + hi);
				if (!(nt > lo && nt < hi)) nt = 0.5 * (lo + hi); // NaN too
				th = nt;
			}
			const double tau = thFire >= 1.0 ? s1 : t + thFire * hh;
			timeTablePropensityAt(std::min(tau, readEnd));
			current_time = tau;
			hazardLeft = 0.0;
			timeTablePanel = hNext;
			return tau;
		}
		hazard += span;
		t = s1;
		av[0] = av[panelNodes-1];
		h = hNext;
	}
	current_time = tLim;
	hazardLeft -= hazard;
	timeTablePanel = h;
	return std::numeric_limits<double>::infinity();
}

bool System::advanceTimeTables(double tStop)
{
	// Moves the clock to the next firing before tStop and returns true, with
	// the propensities read there for getNextRxn(); or moves it to tStop and
	// returns false.  A waiting time is drawn from the propensities at the
	// clock.  A draw that passes the next breakpoint is dropped there, the
	// tables are read again, and the waiting time is drawn anew, which is exact
	// for a step table because the waiting time is memoryless.  Where a linear
	// table ramps, the draw is spent along the integrated propensity instead.
	// A draw that reaches tStop first is kept for the next call (stepTo), and a
	// breakpoint on tStop is read there.
	const double inf = std::numeric_limits<double>::infinity();
	while (current_time < tStop) {
		const double nextBreak = nextTimeBreakpoint(current_time);
		const double panelCap = timeTablePanelCap(current_time, nextBreak);
		if (panelCap < inf) {
			a_tot = selector->getCheckedAtot();
			checkFiniteAtot();
			if (!pendingStepEventValid) {
				pendingStepHazard = -log(rng_.random_open());
				pendingStepEventValid = true;
			}
			const double segEnd = std::min(nextBreak, tStop);
			const double readEnd = segEnd == nextBreak ? std::nextafter(segEnd, -inf) : segEnd;
			if (nextTimeTableFiring(pendingStepHazard, segEnd, readEnd, panelCap) > segEnd) {
				if (segEnd == nextBreak) {
					invalidateStepToCache();
					timeTablePanel = 0.0;
					recompute_A_tot();
				}
				continue;
			}
			invalidateStepToCache();
			if (!(a_tot > 0.0)) continue; // a rate that reads 0 there, within rounding
			return true;
		}

		if (!pendingStepEventValid) {
			a_tot = selector->getCheckedAtot();
			checkFiniteAtot();
			if (a_tot > 0) {
				pendingStepEventTime = current_time + (-log(rng_.random_open()) / a_tot);
				pendingStepEventValid = true;
			} else if (nextBreak <= tStop && nextBreak < inf) {
				current_time = nextBreak;
				recompute_A_tot();
				continue;
			} else {
				if (tStop < inf) current_time = tStop;
				return false;
			}
		}
		if (pendingStepEventTime >= nextBreak && nextBreak <= tStop) {
			current_time = nextBreak;
			invalidateStepToCache();
			recompute_A_tot();
			continue;
		}
		if (pendingStepEventTime >= tStop) {
			current_time = tStop;
			return false;
		}
		current_time = pendingStepEventTime;
		invalidateStepToCache();
		return true;
	}
	return false;
}

double System::stepTo(double stoppingTime)
{
	refreshDirtyGlobalLocalFunctions();
	if(!timeBreakpoints.empty()) {
		// A rate law reads a table indexed by time (#142).  Read the tables
		// at the clock, which equilibrate() or setCurrentTime() may have moved,
		// and step across their breakpoints.
		recompute_A_tot();
		while(advanceTimeTables(stoppingTime)) {
			double randElement = getNextRxn();
			// Nothing to fire: the total was left over from rounding.
			if(nextReaction == NULL) continue;
			globalEventCounter++;
			nextReaction->fire(randElement);
			recompute_A_tot();
		}
		current_time = stoppingTime; return current_time;
	}
	while(current_time < stoppingTime)
	{
		if(!pendingStepEventValid) {
			// Preserve the pending waiting-time draw across output boundaries so
			// repeated stepTo() calls consume the same RNG stream as sim().
			a_tot = selector->getCheckedAtot();
			checkFiniteAtot();
			if(a_tot > 0) {
				pendingStepEventTime =
					current_time + (-log(rng_.random_open()) / a_tot);
				pendingStepEventValid = true;
			} else {
				current_time = stoppingTime;
				cout << "Total propensity is zero, no further rxns can fire in this step." << endl;
				break;
			}
		}

		// Check if we've reached stopping time
		if(pendingStepEventTime >= stoppingTime) {
			break;
		}

		// Select and fire the next reaction
		double randElement = getNextRxn();
		if(nextReaction == NULL) {
			invalidateStepToCache();
			break;
		}

		current_time = pendingStepEventTime;
		globalEventCounter++;

		nextReaction->fire(randElement);
		invalidateStepToCache();

		// Recompute all propensities at each step to ensure time-dependent functions are updated correctly
		if (hasTimeDependentFunctions) {
			unsigned int n_rxns = allReactions.size();
			for(unsigned int r=0; r<n_rxns; r++) {
				allReactions.at(r)->update_a();
			}
			recompute_A_tot();
		}
	}

	current_time = stoppingTime; return current_time;
}


void System::singleStep()
{
	invalidateStepToCache();
	cout<<"  -System is at time: "<<this->current_time<<endl;
	double delta_t = 0;

	refreshDirtyGlobalLocalFunctions();
	recompute_A_tot();
	cout<<"  -total propensity (a_total) calculated as: "<<a_tot<<endl;
	double eventTime;
	if(!timeBreakpoints.empty()) {
		// A rate law reads a table indexed by time (#142): the next firing
		// may come only past one of the tables' breakpoints.
		const double startTime = current_time;
		if(!advanceTimeTables(std::numeric_limits<double>::infinity())) {
			cout<<"  -Total propensity is zero, no further rxns can fire."<<endl;
			return;
		}
		eventTime = current_time;
		delta_t = eventTime - startTime;
	}
	else if(a_tot>0) {
		delta_t = -log(rng_.random_open()) / a_tot;
		eventTime = current_time + delta_t;
	}
	else
	{
		//Otherwise, we can't react for the rest of this step
		delta_t=0;
		cout<<"  -Total propensity is zero, no further rxns can fire."<<endl;
		return;
	}

	cout<<" -calculated time step is: "<<delta_t<<" seconds";
	double randElement = getNextRxn();
	if(nextReaction == 0) {
		cout<<"  -No reaction can fire."<<endl;
		return;
	}

	//Increment time
	current_time = eventTime;

	cout<<"  -Firing: "<<endl;
	nextReaction->printDetails();;

	//5: Fire Reaction! (takes care of updates to lists and observables)
	nextReaction->fire(randElement);
	cout<<"  -System time is now at time: "<<current_time<<endl;

	globalEventCounter++;
}

void System::equilibrate(double duration)
{
	invalidateStepToCache();
	double startTime = current_time;
	stepTo(startTime + duration);
	current_time = startTime;
	invalidateStepToCache();
}

void System::equilibrate(double duration, int statusReports)
{
	if(duration<=0) return;

	if(statusReports<=0) {
		equilibrate(duration);
		return;
	}
	double stepLength = duration / (double)statusReports; double eTime = 0;
	for(int i=0; i<statusReports; i++)
	{
		equilibrate(stepLength);
		eTime+=stepLength;
		cout<<"Equilibration has now elapsed for: "<<eTime<<" seconds."<<endl;
	}

}

void System::addComplexToSpeciesObservables(Complex *c) {
	if (!useComplex || c == NULL) return;
	// Without on-the-fly observables a firing counts nothing either: the
	// counts are made afresh at each output, from the complexes marked here.
	if (!onTheFlyObservables) { c->setSpeciesObsDirty(); return; }
	for (unsigned int i = 0; i < speciesObservables.size(); i++) {
		int matches = speciesObservables[i]->isObservable(c);
		if (matches > 0) speciesObservables[i]->add(matches);
	}
}

void System::removeComplexFromSpeciesObservables(Complex *c) {
	if (!useComplex || c == NULL) return;
	if (!onTheFlyObservables) { c->setSpeciesObsDirty(); return; }
	for (unsigned int i = 0; i < speciesObservables.size(); i++) {
		int matches = speciesObservables[i]->isObservable(c);
		if (matches > 0) speciesObservables[i]->subtract(matches);
	}
}

bool System::replenishFixedSpeciesInFiring() {
	bool updated = false;
	for (unsigned int i = 0; i < allMoleculeTypes.size(); i++) {
		MoleculeType *mt = allMoleculeTypes[i];
		if (!mt->isFixed()) continue;

		// Hold each fixed species by its exact component states (and compartment),
		// not by its molecule type.
		for (const MoleculeType::FixedSpecies &f : mt->getFixedSpecies()) {
			int current = 0;
			for (int j = 0; j < mt->getMoleculeCount(); j++) {
				if (mt->isOfFixedSpecies(mt->getMolecule(j), f)) {
					current++;
				}
			}

			// Replenish: create molecules of the fixed species.
			// genDefaultMolecule() may recycle a previously removed molecule with
			// leftover states, so explicitly set every component state.
			while (current < f.count) {
				Molecule *fresh = mt->genDefaultMolecule(f.compartment);
				for (int c = 0; c < mt->getNumOfComponents(); c++) {
					fresh->setComponentState(c, f.states[c]);
				}

				mt->addMoleculeToRunningSystem(fresh);
				// a free molecule is a complex of its own (#178: guard with useComplex)
				if (useComplex) addComplexToSpeciesObservables(fresh->getComplex());
				// Initialize species-scope Type-I local functions on the new molecule (#175).
				for (int lfIdx = 0; lfIdx < mt->getNumOfTypeIFunctions(); lfIdx++) {
					LocalFunction *lf = mt->getTypeILocalFunction(lfIdx);
					if (lf != 0 && lf->getEvaluateComplexScope()) {
						if (useComplex) lf->evaluateOn(fresh->getComplex());
						else lf->evaluateOn(fresh, LocalFunction::SPECIES);
					}
				}
				updated = true;
				current++;
			}

			// Suppress: remove excess molecules of this fixed species if a reaction created more
			while (current > f.count) {
				bool removed = false;
				for (int j = mt->getMoleculeCount() - 1; j >= 0; j--) {
					Molecule *excess = mt->getMolecule(j);
					if (mt->isOfFixedSpecies(excess, f)) {
						if (useComplex) removeComplexFromSpeciesObservables(excess->getComplex());
						mt->removeMoleculeFromRunningSystem(excess);
						removed = true;
						updated = true;
						current--;
						break;
					}
				}
				// If we couldn't find a matching free molecule to remove, break the loop
				if (!removed) break;
			}
		}
	}

	if (updated) {
		invalidateStepToCache();
	}
	return updated;
}

void System::replenishFixedSpecies() {
	bool startedHold = !deferringFiringPropensityUpdates;
	if (startedHold) beginDeferredFiringPropensityUpdates();
	bool updated = replenishFixedSpeciesInFiring();
	if (startedHold) endDeferredFiringPropensityUpdates();

	if (updated) {
		// Replenishment updates observables, so system-observable-dependent
		// local functions must be refreshed before propensities are rebuilt.
		refreshDirtyGlobalLocalFunctions();
		recompute_A_tot();
	}
}


void System::saveConcentrations() {
	if (savedSnapshot == nullptr) {
		savedSnapshot = new SystemSnapshot();
	}
	savedSnapshot->capture(this);
	cout << "Saved current concentrations." << endl;
}

void System::resetConcentrations() {
	if (savedSnapshot == nullptr || !savedSnapshot->isValid()) {
		cerr << "Error: no saved concentrations to reset to." << endl;
		return;
	}
	invalidateStepToCache();
	savedSnapshot->restore(this);
	cout << "Reset concentrations to saved state." << endl;
}

void System::addConcentration(const string& speciesPattern, int count) {
	invalidateStepToCache();
	// Try to find the molecule type name (substring before parenthesis or entire string)
	string molTypeName = speciesPattern;
	size_t parenPos = speciesPattern.find('(');
	if (parenPos != string::npos) {
		molTypeName = speciesPattern.substr(0, parenPos);
	}

	MoleculeType *mt = getMoleculeTypeByName(molTypeName);
	if (mt == nullptr) {
		cerr << "Error: MoleculeType " << molTypeName << " not found for addConcentration" << endl;
		return;
	}

	bool startedHold = !deferringFiringPropensityUpdates;
	if (startedHold) beginDeferredFiringPropensityUpdates();
	for (int i = 0; i < count; i++) {
		Molecule *mol = mt->genDefaultMolecule(getDefaultCompartment());
		mt->addMoleculeToRunningSystem(mol);
		// a new molecule is a complex of its own (#178: guard with useComplex)
		if (useComplex) addComplexToSpeciesObservables(mol->getComplex());
		// Initialize species-scope Type-I local functions on the new molecule (#175).
		for (int f = 0; f < mt->getNumOfTypeIFunctions(); f++) {
			LocalFunction *lf = mt->getTypeILocalFunction(f);
			if (lf != 0 && lf->getEvaluateComplexScope()) {
				if (useComplex) lf->evaluateOn(mol->getComplex());
				else lf->evaluateOn(mol, LocalFunction::SPECIES);
			}
		}
	}
	if (startedHold) endDeferredFiringPropensityUpdates();
	refreshDirtyGlobalLocalFunctions();
	cout << "Added " << count << " copies of " << speciesPattern << endl;
}

void System::recalculateAllObservables() {
	for (auto obsIter = obsToOutput.begin(); obsIter != obsToOutput.end(); ++obsIter) {
		(*obsIter)->clear();
	}

	for (auto molTypeIter = allMoleculeTypes.begin(); molTypeIter != allMoleculeTypes.end(); ++molTypeIter) {
		(*molTypeIter)->addAllToObservables();
	}

	int match = 0;
	int nSpeciesObs = (int)speciesObservables.size();
	Complex * complex;
	allComplexes.resetComplexIter();
	while ((complex = allComplexes.nextComplex())) {
		if (complex->isAlive()) {
			complex->ensureSpeciesObsCache(nSpeciesObs);
			for (int i = 0; i < nSpeciesObs; i++) {
				match = speciesObservables[i]->isObservable(complex);
				complex->getSpeciesObsCache()[i] = match;
			}
			complex->clearSpeciesObsDirty();
		}
	}
}

void System::updateAllReactionPropensities() {
	invalidateStepToCache();
	recompute_A_tot();
}

void System::destroyAllMolecules() {
	invalidateStepToCache();
	// For each MoleculeType, remove all molecules. removeAllMolecules() unbinds
	// every molecule and decrements the per-type live count to zero, but leaves
	// the Molecule objects in their MoleculeList pools for reuse (see the note
	// there). Unbinding routes through Complex::updateComplexMembership(), which
	// splits each former complex back into singletons, so the pooled molecules
	// stay paired with valid, in-range complex IDs.
	for (auto molTypeIter = allMoleculeTypes.begin(); molTypeIter != allMoleculeTypes.end(); ++molTypeIter) {
		(*molTypeIter)->removeAllMolecules();
	}

	// Deliberately do NOT clearAllComplexes() here. The Complex objects are
	// referenced by the recycled pool molecules via ID_complex; deleting them
	// would leave those molecules pointing at freed/out-of-range complexes the
	// next time genDefaultMolecule() hands them back during restore. The complex
	// list and its available-complex queue stay internally consistent across the
	// destroy/recreate cycle on their own.

	// Reset all observable counts
	for (auto obsIter = obsToOutput.begin(); obsIter != obsToOutput.end(); ++obsIter) {
		(*obsIter)->clear();
	}

	for (auto obsIter = speciesObservables.begin(); obsIter != speciesObservables.end(); ++obsIter) {
		(*obsIter)->clear();
	}
}

void System::outputAllObservableNames()
{

	////////////////
	// NOTE!!!  IF YOU CHANGE ANYTHING HERE, BE SURE TO UPDATE BOTH THE GDAT FORMAT AND CSV FORMAT!!!

	if(!useBinaryOutput) {
		if(!csvFormat) {
			outputFileStream<<"#          time";
			//for(molTypeIter = allMoleculeTypes.begin(); molTypeIter != allMoleculeTypes.end(); molTypeIter++ )
			//	(*molTypeIter)->outputObservableNames(outputFileStream);

			int totalSpaces = 16;

			for(obsIter = obsToOutput.begin(); obsIter != obsToOutput.end(); obsIter++) {
				string nm = (*obsIter)->getName();
				int spaces = totalSpaces-nm.length();
				if(spaces<1) { spaces = 1; }
				for(int k=0; k<spaces; k++) {
					outputFileStream<<" ";
				}
				// outputFileStream<<"\t";
				outputFileStream<<nm;;
			}

			if(outputGlobalFunctionValues)
				for( functionIter = globalFunctions.begin(); functionIter != globalFunctions.end(); functionIter++ )
				{
					string nm = (*functionIter)->getNiceName();
					int spaces = totalSpaces-nm.length();
					if(spaces<1) { spaces = 1; }
					for(int k=0; k<spaces; k++) {
						outputFileStream<<" ";
					}
					// outputFileStream<<"\t";
					outputFileStream<<nm;;
				}
			if(outputEventCounter) {
				string nm = "EventCount";
				int spaces = totalSpaces-nm.length();
				if(spaces<1) { spaces = 1; }
				for(int k=0; k<spaces; k++) {
					outputFileStream<<" ";
				}
				// outputFileStream<<"\t";
				outputFileStream<<nm;;
			}

			outputFileStream<<endl;
		} else {

			// CSV FORMATTED OUTPUT
			outputFileStream<<"time";

			for(obsIter = obsToOutput.begin(); obsIter != obsToOutput.end(); obsIter++) {
				string nm = (*obsIter)->getName();
				outputFileStream<<", "<<nm;;
			}

			if(outputGlobalFunctionValues)
				for( functionIter = globalFunctions.begin(); functionIter != globalFunctions.end(); functionIter++ )
				{
					string nm = (*functionIter)->getNiceName();
					outputFileStream<<", "<<nm;;
				}
			if(outputEventCounter) {
				string nm = "EventCount";
				outputFileStream<<", "<<nm;;
			}

			outputFileStream<<endl;
		}
	} else {
		cout<<"Warning: You cannot output observable names when outputting in Binary Mode."<<endl;
	}
}


void System::outputAllObservableCounts()
{
	outputAllObservableCounts(this->current_time,globalEventCounter);
}

void System::outputAllObservableCounts(double time)
{
	outputAllObservableCounts(time,globalEventCounter);
}



void System::outputAllObservableCounts(double cSampleTime, int eventCounter)
{
	// A sampled output may be requested between stochastic events.  Evaluate
	// generic time-dependent functions at the requested sample time while
	// preserving the simulator's actual event clock for the caller.
	double simulationTime = current_time;
	current_time = cSampleTime;

	if(!onTheFlyObservables)
	{
		for(obsIter = obsToOutput.begin(); obsIter != obsToOutput.end(); obsIter++)
		{	(*obsIter)->clear();   }

		for(molTypeIter = allMoleculeTypes.begin(); molTypeIter != allMoleculeTypes.end(); molTypeIter++ )
		{	(*molTypeIter)->addAllToObservables(); 	}

		int match = 0;
		int nSpeciesObs = (int)speciesObservables.size();

	  	Complex * complex;
	  	allComplexes.resetComplexIter();
	  	while(  (complex = allComplexes.nextComplex()) )
	  	{
	  		if( complex->isAlive() )
	  		{
				complex->ensureSpeciesObsCache(nSpeciesObs);

				if (complex->isSpeciesObsDirty()) {
					for (int i=0; i<nSpeciesObs; i++) {
						match = speciesObservables[i]->isObservable(complex);
						complex->getSpeciesObsCache()[i] = match;
					}
					complex->clearSpeciesObsDirty();
				}

				for (int i=0; i<nSpeciesObs; i++) {
					match = complex->getSpeciesObsCache()[i];
					for (int k=0; k<match; k++) speciesObservables[i]->straightAdd();
				}
	  		}
	  	}
	}


	if(useBinaryOutput) {
		double count=0.0; int oTot=0;

		outputFileStream.write((char *)&cSampleTime, sizeof(double));
		for(obsIter = obsToOutput.begin(); obsIter != obsToOutput.end(); obsIter++) {
			count=((double)(*obsIter)->getCount());
			outputFileStream.write((char *) &count, sizeof(double));
		}
		if(outputGlobalFunctionValues) {
			for( functionIter = globalFunctions.begin(); functionIter != globalFunctions.end(); functionIter++ ) {
				// AS-2021
				if ((*functionIter)->fileFunc==true) {
					if ((*functionIter)->getCtrType() == "System") {
						(*functionIter)->fileUpdate(cSampleTime);
					} else {
						(*functionIter)->fileUpdate();
					}
				}
				// AS-2021
				count=FuncFactory::Eval((*functionIter)->p);
				outputFileStream.write((char *) &count, sizeof(double));
			}
		}
		if(outputEventCounter) {
			count=eventCounter;
			outputFileStream.write((char *) &count, sizeof(double));
		}
	}
	else {
		if(!csvFormat) {
			outputFileStream<<cSampleTime;
			for(obsIter = obsToOutput.begin(); obsIter != obsToOutput.end(); obsIter++) {
				outputFileStream<<"\t"<<((double)(*obsIter)->getCount());
			}

			if(outputGlobalFunctionValues) {
				for( functionIter = globalFunctions.begin(); functionIter != globalFunctions.end(); functionIter++ ) {
					// AS-2021
					if ((*functionIter)->fileFunc==true) {
						if ((*functionIter)->getCtrType() == "System") {
							(*functionIter)->fileUpdate(cSampleTime);
						} else {
							(*functionIter)->fileUpdate();
						}
					}
					// AS-2021
					outputFileStream<<"  "<<FuncFactory::Eval((*functionIter)->p);
				}
			}
			if(outputEventCounter) {
				outputFileStream<<"\t"<<eventCounter;
			}

			outputFileStream<<endl;
		} else {
			outputFileStream<<cSampleTime;
			for(obsIter = obsToOutput.begin(); obsIter != obsToOutput.end(); obsIter++) {
				outputFileStream<<", "<<((double)(*obsIter)->getCount());
			}

			if(outputGlobalFunctionValues) {
				for( functionIter = globalFunctions.begin(); functionIter != globalFunctions.end(); functionIter++ ) {
					// AS-2021
					if ((*functionIter)->fileFunc==true) {
						if ((*functionIter)->getCtrType() == "System") {
							(*functionIter)->fileUpdate(cSampleTime);
						} else {
							(*functionIter)->fileUpdate();
						}
					}
					// AS-2021
					outputFileStream<<", "<<FuncFactory::Eval((*functionIter)->p);
				}
			}
			if(outputEventCounter) {
				outputFileStream<<", "<<eventCounter;
			}

			outputFileStream<<endl;
		}
	}

	current_time = simulationTime;

}

void System::printAllObservableCounts()
{
	printAllObservableCounts(current_time,globalEventCounter);
}

void System::printAllObservableCounts(double cSampleTime)
{
	printAllObservableCounts(cSampleTime,globalEventCounter);
}

void System::printAllObservableCounts(double cSampleTime,int eventCounter)
{
	double simulationTime = current_time;
	current_time = cSampleTime;

	cout<<"Time";
	for(obsIter = obsToOutput.begin(); obsIter != obsToOutput.end(); obsIter++)
		cout<<"\t"<<(*obsIter)->getName();
	if(outputGlobalFunctionValues)
		for( functionIter = globalFunctions.begin(); functionIter != globalFunctions.end(); functionIter++ )
			cout<<"\t"<<(*functionIter)->getNiceName();
	if(outputEventCounter) {
		cout<<"\tEventCount";
	}

	cout<<endl;

  	cout<<cSampleTime;
	for(obsIter = obsToOutput.begin(); obsIter != obsToOutput.end(); obsIter++)
		cout<<"\t"<<(*obsIter)->getCount();
	if(outputGlobalFunctionValues) {
		for( functionIter = globalFunctions.begin(); functionIter != globalFunctions.end(); functionIter++ ) {
					// AS-2021
					if ((*functionIter)->fileFunc==true) {
						if ((*functionIter)->getCtrType() == "System") {
							(*functionIter)->fileUpdate(cSampleTime);
						} else {
							(*functionIter)->fileUpdate();
						}
					}
					// AS-2021
					cout<<"\t"<<FuncFactory::Eval((*functionIter)->p)<<endl;
		}
	}
	if(outputEventCounter) {
		cout<<"\t"<<eventCounter;
	}
	cout<<endl;
	current_time = simulationTime;
}


// NETGEN  moved to ComplexList
/*
void System::printAllComplexes()
{
	cout<<"All System Complexes:"<<endl;
	for(complexIter = allComplexes.begin(); complexIter != allComplexes.end(); complexIter++ )
		(*complexIter)->printDetails();
	cout<<endl;
}
*/


bool System::saveSpecies(const string& filename)
{
	bool debugOut = false;

	//open the output filestream
	ofstream speciesFile;
	speciesFile.open(filename.c_str());
	if(!speciesFile.is_open()) {
		cerr<<"Error in System when calling System::saveSpecies(string)!  Cannot open output stream to file "<<filename<<". "<<endl;
		cerr<<"quitting."<<endl;
		exit(1);
	}

	cout<<"\n\nsaving list of final molecular species..."<<endl;

	// create a couple data structures to store results as we go
	list <Molecule *> molecules;
	map <int,bool> reportedMolecules;
	map <string,int> reportedSpecies;

	// loop over all the types of molecules that exist
	for(unsigned int k=0; k<allMoleculeTypes.size(); k++) {
		MoleculeType *mt = allMoleculeTypes.at(k);

		// loop over every individual molecule
		for(int j=0; j<mt->getMoleculeCount(); j++) {
			Molecule *m0 = mt->getMolecule(j);
			int uid = m0->getUniqueID();
			if(reportedMolecules.count(uid)) continue;

			molecules.clear();
			m0->traverseBondedNeighborhood(molecules, ReactionClass::NO_LIMIT);

			string speciesString;
			speciesString.reserve(128 * molecules.size());
			vector<vector<int>*> bondNumberMap;
			bool isFirst = true;

			for(Molecule *m : molecules) {
				reportedMolecules[m->getUniqueID()] = true;

				if(isFirst) {
					speciesString.append(m->getMoleculeTypeName());
					speciesString.append("(");
					isFirst = false;
				} else {
					speciesString.append(".");
					speciesString.append(m->getMoleculeTypeName());
					speciesString.append("(");
				}

				int thisID = m->getUniqueID();
				int nComp = m->getMoleculeType()->getNumOfComponents();
				for(int s=0; s<nComp; s++) {
					string compName = m->getMoleculeType()->getComponentName(s);
					if(m->getMoleculeType()->isEquivalentComponent(s)) {
						compName = m->getMoleculeType()->getEquivalenceClassComponentNameFromComponentIndex(s);
					}
					if(s==0) {
						speciesString.append(compName);
					} else {
						speciesString.append(",");
						speciesString.append(compName);
					}

					if(m->getComponentState(s) >= 0) {
						speciesString.append("~");
						speciesString.append(m->getMoleculeType()->getComponentStateName(s, m->getComponentState(s)));
					}

					if(m->isBindingSiteBonded(s)) {
						int partnerID = m->getBondedMolecule(s)->getUniqueID();
						int partnerSite = m->getBondedMoleculeBindingSiteIndex(s);
						int thisBondNumber = -1;

						int aID = thisID;
						int aSite = s;
						int bID = partnerID;
						int bSite = partnerSite;
						if(aID > bID || (aID == bID && aSite > bSite)) {
							swap(aID, bID);
							swap(aSite, bSite);
						}

						vector<int> *key = new vector<int>(4);
						(*key)[0] = aID;
						(*key)[1] = aSite;
						(*key)[2] = bID;
						(*key)[3] = bSite;

						bool foundExistingBond = false;
						for(unsigned int bnmIndex=0; bnmIndex<bondNumberMap.size(); bnmIndex++) {
							vector<int> *existing = bondNumberMap[bnmIndex];
							if((*existing)[0]==(*key)[0] && (*existing)[1]==(*key)[1] &&
							   (*existing)[2]==(*key)[2] && (*existing)[3]==(*key)[3]) {
								thisBondNumber = bnmIndex + 1;
								foundExistingBond = true;
								if(debugOut) cout<<"Found bond number: "<<thisBondNumber<<endl;
								break;
							}
						}

						if(!foundExistingBond) {
							bondNumberMap.push_back(key);
							thisBondNumber = bondNumberMap.size();
							if(debugOut) cout<<"Creating bond number: "<<thisBondNumber<<endl;
						} else {
							delete key;
						}

						speciesString.append("!");
						speciesString.append(NFutil::toString(thisBondNumber));
					}
			}

			speciesString.append(")");
			if(m->getCompartment() != nullptr) {
				speciesString.append("@");
				speciesString.append(m->getCompartment()->getId());
			}
		}

		reportedSpecies[speciesString] += mt->getMolecule(j)->getPopulation();

		for(vector<int> *p : bondNumberMap) delete p;
		}
	}

	speciesFile<<"# nfsim generated species list for system: '"<< this->name <<"'\n";
	speciesFile<<"# warning! this feature is not yet fully tested! \n";
	for ( map<string,int>::iterator  it=reportedSpecies.begin() ; it != reportedSpecies.end(); ++it )
		speciesFile << (*it).first << "  " << (*it).second << "\n";
	speciesFile.flush();
	speciesFile.close();
	return true;
}

void System::printAllReactions()
{
	recompute_A_tot();
	cout<<"All System Reactions:"<<endl;
	for(rxnIter = allReactions.begin(); rxnIter != allReactions.end(); rxnIter++ )
	{
		(*rxnIter)->printDetails();
	}
	cout<<endl;
}


void System::printAllMoleculeTypes()
{
	cout<<"All System Molecule Types:"<<endl;
	for(molTypeIter = allMoleculeTypes.begin(); molTypeIter != allMoleculeTypes.end(); molTypeIter++ )
	{
		(*molTypeIter)->printDetails();
	}
	cout<<endl;
}

void System::outputAllMoleculeTypes() {
	for(molTypeIter = allMoleculeTypes.begin(); molTypeIter != allMoleculeTypes.end(); molTypeIter++ )
	{
		moleculeTypeFileStream <<
		(*molTypeIter)->getTypeID() << "\t" << (*molTypeIter)->getName() << '\n';
	}
	moleculeTypeFileStream << this->getLastRxnTime() << "\tlast_rxn_firing_time" << '\n';
	moleculeTypeFileStream << this->current_time << "\tsimulated_time" << '\n';
	moleculeTypeFileStream << this->current_cpu_time << "\tcpu_time" << '\n';
	moleculeTypeFileStream.close();
}

void System::outputAllRxnFiringCounts() {
	for(rxnIter = allReactions.begin(); rxnIter != allReactions.end(); rxnIter++ )
	{
		rxnListFileStream <<
		(*rxnIter)->getRxnId() << "\t" <<
			(*rxnIter)->getFireCounter() << "\t" << (*rxnIter)->getName() << '\n';
	}
	rxnListFileStream.close();
}

// NETGEN  moved to ComplexList
/*
void System::outputComplexSizes(double cSampleTime)
{
	int size = 0;
	outputFileStream<<"\t"<<cSampleTime;
	for(complexIter = allComplexes.begin(); complexIter != allComplexes.end(); complexIter++ )
	{
		size = (*complexIter)->getComplexSize();
		if(size!=0) outputFileStream<<"\t"<<size;
	}
	outputFileStream<<endl;
}


double System::outputMeanCount(MoleculeType *m)
{
	int count = 0;
	int sum = 0;
	int allSum = 0;
	int allCount=0;
	int size=0;
	outputFileStream<<"\t"<<current_time;
	for(complexIter = allComplexes.begin(); complexIter != allComplexes.end(); complexIter++ )
	{
		size = (*complexIter)->getMoleculeCountOfType(m);
		if(size>=2) { count++; sum+=size;}
		if(size>=1) { allSum+=size; allCount++; }

	}
	//cout<<sum<<"/"<<count<<"   "<<allSum<<"/"<<allCount<<endl;
	if(count!=0) {
		outputFileStream<<"\t"<<((double)sum/(double)count)<<endl;
		return ((double)sum/(double)count);
	}
	else
	{
		outputFileStream<<"\t"<<0.0<<endl;
		return 0.0;
	}

	return ((double)sum/(double)count);
}


double System::calculateMeanCount(MoleculeType *m)
{
	int count = 0;
	int sum = 0;
	int allSum = 0;
	int allCount=0;
	int size=0;

	for(complexIter = allComplexes.begin(); complexIter != allComplexes.end(); complexIter++ )
	{
		size = (*complexIter)->getMoleculeCountOfType(m);
		if(size>=2) { count++; sum+=size; }
		if(size>=1) { allSum+=size; allCount++; }
	}
	return ((double)sum/(double)count);
}

void System::outputMoleculeTypeCountPerComplex(MoleculeType *m)
{
	int size = 0;
	outputFileStream<<"\t"<<current_time;
	for(complexIter = allComplexes.begin(); complexIter != allComplexes.end(); complexIter++ )
	{
		size = (*complexIter)->getMoleculeCountOfType(m);

		if(size>=1) outputFileStream<<"\t"<<size;
	}
	outputFileStream<<endl;

}
*/

void System::printIndexAndNames()
{
	cout<<"All System Molecules:"<<endl;
	int idxCounter = 0;
	for(molTypeIter = allMoleculeTypes.begin(); molTypeIter != allMoleculeTypes.end(); molTypeIter++ )
	{
		cout<<idxCounter++<<"\t"<<(*molTypeIter)->getName()<<endl;
	}
	cout<<endl<<"All System Rxns:"<<endl;
	idxCounter = 0;
	for(rxnIter = allReactions.begin(); rxnIter != allReactions.end(); rxnIter++ )
	{
		cout<<idxCounter++<<"\t"<<(*rxnIter)->getName()<<endl;
	}
	cout<<endl;
}



void System::addLocalFunction(LocalFunction *lf) {
	localFunctions.push_back(lf);
	if (lf != 0 && lf->dependsOnGlobalObservable())
		hasGlobalDependentLocalFunctions = true;
}


void System::refreshDirtyGlobalLocalFunctions() {
	if (!globalLocalFunctionsDirty) {
		// bngsim: no count a function reads changed since the last refresh,
		// so every value taken since then was taken at the counts there are.
		globalLocalFunctionEvaluatedSinceRefresh = false;
		refusePendingNegativeRateFactors();
		return;
	}
	// Clear first: evaluateOn() may update DOR propensities, which must not
	// re-enter this refresh.
	globalLocalFunctionsDirty = false;
	// bngsim: a firing takes each molecule it changes out of every observable
	// and counts it in again before it evaluates any function, so every firing
	// marks the functions stale, even where no count a function reads ends
	// where it began. Walk them only if such a count moved since the last
	// refresh, or changed after a value was taken (noteFunctionReadCountChanged).
	// Walking at every firing, a local function that read Atot = A(), a total
	// no rule changes, outside its argument took 125 s with 10000 A and B,
	// where it took 0.06 s before the refresh (ruleworld/nfsim#104).
	bool walk = globalLocalFunctionsMustWalk || !refreshCountsTaken;
	globalLocalFunctionsMustWalk = false;
	if (!refreshCountsTaken) {
		for (unsigned int i = 0; i < obsToOutput.size(); i++) {
			if (obsToOutput.at(i)->isReadByLocalFunction()) {
				refreshReadObservables.push_back(obsToOutput.at(i));
				refreshReadCounts.push_back(obsToOutput.at(i)->getCount());
			}
		}
		refreshCountsTaken = true;
	} else {
		for (unsigned int i = 0; i < refreshReadObservables.size(); i++) {
			const int c = refreshReadObservables.at(i)->getCount();
			if (c != refreshReadCounts.at(i)) {
				refreshReadCounts.at(i) = c;
				walk = true;
			}
		}
	}
	if (walk) {
		for (unsigned int i = 0; i < localFunctions.size(); i++) {
			LocalFunction *lf = localFunctions.at(i);
			if (lf != 0 && lf->dependsOnGlobalObservable())
				lf->refreshTypeIIValues();
		}
	}
	globalLocalFunctionEvaluatedSinceRefresh = false;
	refusePendingNegativeRateFactors();
}


void System::refusePendingNegativeRateFactors() {
	if (pendingNegativeRateRxns.empty()) return;
	vector <ReactionClass *> rxns;
	rxns.swap(pendingNegativeRateRxns);
	string refusal;
	for (unsigned int i = 0; i < rxns.size(); i++) {
		string why = rxns.at(i)->takePendingNegativeRateFactors();
		if (refusal.empty()) refusal = why;
	}
	if (!refusal.empty()) throw std::runtime_error(refusal);
}

void System::checkFiniteAtot() const {
	if (std::isfinite(a_tot)) return;
	for (unsigned int r = 0; r < allReactions.size(); ++r) {
		double ra = allReactions.at(r)->get_a();
		if (!std::isfinite(ra)) {
			std::ostringstream msg;
			msg << "ReactionRule " << allReactions.at(r)->getName()
			    << " has non-finite propensity (" << ra
			    << ") at time " << current_time << ".";
			throw std::runtime_error(msg.str());
		}
	}
	std::ostringstream msg;
	msg << "System has non-finite total propensity (" << a_tot
	    << ") at time " << current_time << ".";
	throw std::runtime_error(msg.str());
}


void System::evaluateAllLocalFunctions() {

	//Don't do all the work if we don't actually have to...
	if(localFunctions.size()==0) return;

	molList.clear();

	//loop through each moleculeType
	for(molTypeIter = allMoleculeTypes.begin(); molTypeIter != allMoleculeTypes.end(); molTypeIter++ ) {

		//Loop through each molecule of that type
		for(int m=0; m<(*molTypeIter)->getMoleculeCount(); m++) {
			Molecule *mol = (*molTypeIter)->getMolecule(m);

			//Only continue if we haven't yet evaluated on this complex
			if(!mol->hasEvaluatedMolecule) {

				//First, grab the molecules in the complex
				//cout<<"in evaluate all local functions"<<endl;
				mol->traverseBondedNeighborhood(molList,ReactionClass::NO_LIMIT);

				//Evaluate all local functions on this complex (#176)
				unsigned int n_lfuncs = localFunctions.size();
				for(unsigned int l=0; l<n_lfuncs; l++) {
					if (localFunctions.at(l)->getEvaluateComplexScope()) {
						// Read with species scope: one evaluation sets the value
						// on every molecule of the complex that keeps it.
						localFunctions.at(l)->evaluateOn(mol,LocalFunction::SPECIES);
					} else {
						// Read with molecule scope only: evaluate on every
						// molecule of the complex so none keep stale rates.
						for(molListIter=molList.begin(); molListIter!=molList.end(); molListIter++) {
							localFunctions.at(l)->evaluateOn(*molListIter,LocalFunction::MOLECULE);
						}
					}
				}

				//Let those molecules know they've been visited
				for(molListIter=molList.begin(); molListIter!=molList.end(); molListIter++) {
					(*molListIter)->hasEvaluatedMolecule=true;
				}

				//clear the list
				molList.clear();
			}
		}
	}

	// Now go back and clear all the molecules of thier local functions...
	for(molTypeIter = allMoleculeTypes.begin(); molTypeIter != allMoleculeTypes.end(); molTypeIter++ )
	{
		for(int m=0; m<(*molTypeIter)->getMoleculeCount(); m++)
			(*molTypeIter)->getMolecule(m)->hasEvaluatedMolecule=false;
	}


}


GlobalFunction * System::getGlobalFunctionByName(string fName) {

	//First, look for the function directly in the list of global functions
	for( functionIter = globalFunctions.begin(); functionIter != globalFunctions.end(); functionIter++ )
		if((*functionIter)->getName()==fName) {
			return (*functionIter);
		}

	//cout<<"!!Warning, the system could not identify the global function: "<<fName<<".\n";
	//cout<<"The calling function might catch this, or your program might crash now."<<endl;
	return 0;
}

CompositeFunction * System::getCompositeFunctionByName(string fName)
{
	int n_cfuncs = (int)compositeFunctions.size();
	for( int i=0; i<n_cfuncs; i++) {
		if(compositeFunctions.at(i)->getName()==fName) {
			return compositeFunctions.at(i);
		}
	}
	//cout<<"!!Warning, the system could not identify the composite function: "<<fName<<".\n";
	//cout<<"The calling function might catch this, or your program might crash now."<<endl;
	return 0;
}

void System::finalizeCompositeFunctions()
{
	int n_cfuncs = (int)compositeFunctions.size();
	for( int i=0; i<n_cfuncs; i++) {
		compositeFunctions.at(i)->finalizeInitialization(this);
	}
	// bngsim: since v2.0.2 a function can call another, and every walk over
	// the calls (evaluation, the observables a rule depends on, the refresh
	// marks) recurses without a bound, so a cycle, which BioNetGen refuses
	// but a hand-written file can hold, overflowed the stack.
	vector <const CompositeFunction *> path;
	set <const CompositeFunction *> checked;
	for( int i=0; i<n_cfuncs; i++) {
		compositeFunctions.at(i)->refuseCallCycle(path, checked);
	}
}


LocalFunction * System::getLocalFunctionByName(string fName)
{
	int n_lfuncs = (int)localFunctions.size();
	for( int i=0; i<n_lfuncs; i++) {
		if(localFunctions.at(i)->getName()==fName) {
			return localFunctions.at(i);
		}
	}
	//cout<<"!!Warning, the system could not identify the local function: "<<fName<<".\n";
	//cout<<"The calling function might catch this, or your program might crash now."<<endl;
	return 0;

}


bool System::addCompositeFunction(CompositeFunction *cf) {
	this->compositeFunctions.push_back(cf);
	return true;
}




Observable * System::getObservableByName(const string& obsName)
{
	for(unsigned int i=0; i<obsToOutput.size(); i++) {
		if(obsToOutput.at(i)->getName().compare(obsName)==0) {
			return obsToOutput.at(i);
		}
	}

	cout.flush();
	cerr<<"!!Warning, the system could not identify the observable: "<<obsName<<".\n";
	cerr<<"The calling function might catch this, or your program might crash now."<<endl;
	return 0;
}



void System::addParameter(const string& name,double value) {
	this->paramMap[name]=value;
}
double System::getParameter(const string& name) {
	return this->paramMap.find(name)->second;
}
double* System::getParameterPtr(const string& name) {
	map<string, double>::iterator it = this->paramMap.find(name);
	if(it == paramMap.end()) {
		cout<<"Warning! System parameter: '"<<name<<"' does not exist."<<endl;
		return NULL;
	}
	return &(it->second);
}
void System::setParameter(const string& name, double value) {
	if(paramMap.find(name)==paramMap.end()) {
		cout<<"Warning! System parameter: '"<<name<<"' does not exist and will not be updated."<<endl;
		return;
	}
	this->paramMap[name]=value;
	map<string, vector<string> >::const_iterator leftOut = rulesLeftOutAtZeroRate.find(name);
	if (leftOut != rulesLeftOutAtZeroRate.end() && value != 0) {
		cout<<"Warning! Parameter '"<<name<<"' is the rate of reaction rule";
		if (leftOut->second.size() > 1) cout<<"s";
		for (unsigned int r = 0; r < leftOut->second.size(); r++)
			cout<<(r == 0 ? " " : ", ")<<"'"<<leftOut->second[r]<<"'";
		cout<<", left out at load because the rate was zero. The new value does not reach it."<<endl;
	}
}
void System::addRuleLeftOutAtZeroRate(const string& parameterName, const string& ruleName) {
	rulesLeftOutAtZeroRate[parameterName].push_back(ruleName);
}
bool System::setCompartmentSizeParameter(const string& compartmentId, const string& parameterName) {
	Compartment *comp = getCompartment(compartmentId);
	if (comp == NULL || paramMap.find(parameterName) == paramMap.end()) return false;
	comp->setSizeParameterName(parameterName);
	return true;
}

set<string> System::functionsReachedFrom(const string& name) const {
	// Depth-first search through the functions that name references.
	set<string> visited;
	vector<string> pending(1, name);
	while (!pending.empty()) {
		string current = pending.back();
		pending.pop_back();
		if (!visited.insert(current).second) continue;
		map<string, vector<string> >::const_iterator it = functionReferences.find(current);
		if (it != functionReferences.end()) {
			pending.insert(pending.end(), it->second.begin(), it->second.end());
		}
	}
	return visited;
}

bool System::functionReadsTime(const string& name) const {
	set<string> reached = functionsReachedFrom(name);
	for (set<string>::const_iterator it = reached.begin(); it != reached.end(); ++it) {
		if (timeReadingFunctions.count(*it)) return true;
	}
	return false;
}

void System::addTimeTable(const string& name, const vector<double>& xs, bool linear) {
	TimeTable table;
	table.xs = xs;
	table.linear = linear;
	table.read = false;
	timeTables[name] = table;
}

bool System::functionReadsTimeTable(const string& name) const {
	set<string> reached = functionsReachedFrom(name);
	for (set<string>::const_iterator it = reached.begin(); it != reached.end(); ++it) {
		if (timeTables.count(*it)) return true;
	}
	return false;
}

void System::useTimeTablesReadBy(const string& functionName) {
	if (timeTables.empty()) return;
	set<string> reached = functionsReachedFrom(functionName);
	bool added = false;
	for (set<string>::const_iterator it = reached.begin(); it != reached.end(); ++it) {
		map<string, TimeTable>::iterator tt = timeTables.find(*it);
		if (tt == timeTables.end() || tt->second.read) continue;
		tt->second.read = true;
		added = true;
		const vector<double> &xs = tt->second.xs;
		// tfun_interpolate_value() reads a table listed in decreasing order,
		// which only a file can give, from the other side: at one of its x
		// values a step gives the value from before that time.  Such a table
		// is read one ulp past each x instead.
		const bool decreasing = xs.size() > 1 && xs[1] < xs[0];
		double first = std::numeric_limits<double>::infinity();
		double last = -first;
		for (size_t i = 0; i < xs.size(); i++) {
			const double x = decreasing
				? std::nextafter(xs[i], std::numeric_limits<double>::infinity()) : xs[i];
			timeBreakpoints.push_back(x);
			first = std::min(first, x);
			last = std::max(last, x);
		}
		// A linear table moves between its first and last x, and holds its
		// end values outside them.
		if (tt->second.linear && first < last) linearTimeRamps.push_back(std::make_pair(first, last));
	}
	if (!added) return;
	std::sort(timeBreakpoints.begin(), timeBreakpoints.end());
	timeBreakpoints.erase(std::unique(timeBreakpoints.begin(), timeBreakpoints.end()),
		timeBreakpoints.end());
}

void System::updateCompartmentSizesFromParameters() {
	for (map<string, Compartment*>::iterator it = compartments.begin(); it != compartments.end(); ++it) {
		Compartment *comp = it->second;
		if (comp == NULL) continue;
		const string& name = comp->getSizeParameterName();
		if (!name.empty()) {
			map<string, double>::const_iterator param = paramMap.find(name);
			if (param != paramMap.end()) comp->setSize(param->second);
		}
	}
}

void System::updateSystemWithNewParameters() {
	invalidateStepToCache();

	// Refresh energy-pattern values from updated parameters before reactions rebuild rates.
	if (energyFunction != nullptr) {
		energyFunction->updateEnergiesFromSystem(this);
	}

	//Update all global functions
	unsigned int n_gfuncs = this->globalFunctions.size();
	for(unsigned int i=0; i<n_gfuncs; i++) {
		globalFunctions.at(i)->updateParameters(this);
	}

	//Update all local functions
	unsigned int n_lfuncs = this->localFunctions.size();
	for(unsigned int i=0; i<n_lfuncs; i++) {
		localFunctions.at(i)->updateParameters(this);
	}

	//Update all composite functions
	unsigned int n_cfuncs = this->compositeFunctions.size();
	for(unsigned int i=0; i<n_cfuncs; i++) {
		compositeFunctions.at(i)->updateParameters(this);
	}

	this->evaluateAllLocalFunctions();
	this->updateCompartmentSizesFromParameters();
	for (unsigned int r = 0; r < allReactions.size(); r++) {
		allReactions.at(r)->refreshZeroOrderVolumeFactor();
		allReactions.at(r)->refreshReactantVolumeFactor();
	}


	//Update all reactions
	unsigned int n_rxns = allReactions.size();
	for(unsigned int r=0; r<n_rxns; r++) {
		allReactions.at(r)->resetBaseRateFromSystemParamter();
		if (allReactions.at(r)->usesZeroOrderVolumeScaling())
			allReactions.at(r)->update_a();
	}


	//Update Atot (the total propensity of the system)
	this->recompute_A_tot();
	// The counts are settled, so a parameter that makes a local function's rate
	// negative is refused here, at the write that made it.
	this->refusePendingNegativeRateFactors();

}
void System::printAllParameters() {
	if(paramMap.size()==0) cout<<"no system parameters to print."<<endl;
	else cout<<"List of all system parameters:"<<endl;
	map<string,double>::iterator iter;
	for( iter = paramMap.begin(); iter != paramMap.end(); iter++ ) {
		cout << "\t" << iter->first << " = " << iter->second << endl;
	}
}

void System::printAllFunctions() {
	cout<<"System Global Functions: "<<endl;
	unsigned int n_gfuncs = this->globalFunctions.size();
	for(unsigned int i=0; i<n_gfuncs; i++) {
		globalFunctions.at(i)->printDetails(this);
	}

	cout<<"\nSystem Composite Functions: "<<endl;
	unsigned int n_cfuncs = this->compositeFunctions.size();
	for(unsigned int i=0; i<n_cfuncs; i++) {
		compositeFunctions.at(i)->printDetails(this);
	}

	cout<<"\nSystem Local Functions: "<<endl;
	unsigned int n_lfuncs = this->localFunctions.size();
	for(unsigned int i=0; i<n_lfuncs; i++) {
		localFunctions.at(i)->printDetails(this);
	}
}

void System::outputAllPropensities(double time, int rxnFired)
{
	if(!propensityDumpStream.is_open()) {

		validateOutputName(this->name);
		string filename = this->name+"_propensity.txt";
		propensityDumpStream.open(filename.c_str());


		if(!outputFileStream.is_open()) {
				cerr<<"Error in System!  cannot open output stream to file "<<filename<<". "<<endl;
				cerr<<"quitting."<<endl;
				exit(1);
		}

		propensityDumpStream<<"time rxn";
		unsigned int n_rxns = allReactions.size();
		for(unsigned int r=0; r<n_rxns; r++) {
			propensityDumpStream<<" ";
			propensityDumpStream<<allReactions[r]->getName();
			for(int rl=0; rl<allReactions[r]->getNumOfReactants(); rl++) {
				propensityDumpStream<<" rL"<<NFutil::toString(rl);
			}
		}
		propensityDumpStream<<endl;
	}

	propensityDumpStream<<time<<" "<<allReactions.at(rxnFired)->getName();
	unsigned int n_rxns = allReactions.size();
	for(unsigned int r=0; r<n_rxns; r++) {
		propensityDumpStream<<" ";
			propensityDumpStream<<allReactions[r]->get_a();
			for(int rl=0; rl<allReactions[r]->getNumOfReactants(); rl++) {
				propensityDumpStream<<" "<<NFutil::toString((int)allReactions[r]->getReactantCount(rl));
		}
	}
	propensityDumpStream<<endl;


}

NFstream& System::getConnectedRxnFileStream()
{
    return connectedRxnFileStream;
}

NFstream& System::getConnectedRxnListFileStream()
{
    return connectedRxnListFileStream;
}
NFstream& System::getReactionFileStream()
{
    return reactionOutputFileStream;
}

NFstream& System::getOutputFileStream()
{
    return outputFileStream;
}
