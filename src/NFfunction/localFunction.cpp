/*
 * localFunction.cpp
 *
 *  Created on: Dec 4, 2008
 *      Author: msneddon
 */


#include "NFfunction.hh"
#include <set>






using namespace std;
using namespace NFcore;
#ifndef NFSIM_USE_EXPRTK
using namespace mu;
#endif



list <Molecule *> LocalFunction::molList;
list <Molecule *>::iterator LocalFunction::molIter;


string LocalFunction::getName() const {
	return this->name;
}
string LocalFunction::getNiceName() const {
	return nicename;
}
string LocalFunction::getExpression() const {
	return originalExpression;
}
string LocalFunction::getParsedExpression() const {
	return parsedExpression;
}



LocalFunction::LocalFunction(System *s,
					string name,
					string originalExpression,
					string parsedExpression,
					vector <string> &args,
					vector <string> &varRefNames,
					vector <string> &varObservableNames,
					vector <Observable *> & varObservables,
					vector <int> &varRefScope,
					vector <string> paramNames)
{
//	cout<<"Attempting to create local function: "<<name<<endl;

	//Some checks to make sure we are doing things ok
	if(args.size()>1) {
		cerr<<"For efficiency, local functions currently support a maximum of 1 argument."<<endl;
		cerr<<"Quitting now."<<endl;
		exit(1);
	}
	if(args.size()<1) {
		cerr<<"When creating a local Function, ERROR!! there were no args, so it is a global function."<<endl;
		cerr<<"Quitting now."<<endl;
		exit(1);
	}

	//Do the basics first...
	this->name = name;
	this->originalExpression=originalExpression;
	this->parsedExpression=parsedExpression;
	// default to false
	this->isEverEvaluatedOnSpeciesScope=false;
	this->readsGlobalObservable=false;
	for(unsigned int i=0; i<varRefScope.size(); i++) {
		if(varRefScope.at(i)==-1) {
			this->readsGlobalObservable=true;
			break;
		}
	}
	this->n_typeImolecules=0;
	this->typeI_mol=new MoleculeType *[s->getNumOfMoleculeTypes()];
	this->typeI_localFunctionIndex=new int[s->getNumOfMoleculeTypes()];
	// remember the system
	this->system = s;

	//Move the vectors into our neat little arrays
	this->n_args=args.size();
	this->argNames = new string[n_args];
	for(unsigned int i=0; i<n_args; i++) {
		this->argNames[i]=args.at(i);
	}

	this->n_varRefs=varRefNames.size();
	this->varRefNames = new string[n_varRefs];
	this->varObservableNames = new string[n_varRefs];
	this->varLocalObservables = new Observable *[n_varRefs];
	this->varRefScope = new int[n_varRefs];
	for(unsigned int i=0; i<n_varRefs; i++) {
		this->varRefNames[i] = varRefNames.at(i);
		this->varObservableNames[i] = varObservableNames.at(i);
		this->varLocalObservables[i] = varObservables.at(i);
		this->varRefScope[i] = varRefScope.at(i);
	}

	this->n_params=paramNames.size();
	this->paramNames = new string[n_params];
	for(unsigned int i=0; i<n_params; i++) {
		this->paramNames[i] = paramNames.at(i);
	}

	//now assemble the nicename
	nicename = this->name + "(";
	for(unsigned int i=0;i<n_args; i++) {
		if(i==0) nicename+=argNames[i];
		else nicename+=","+argNames[i];
	}
	nicename+=")";

	p=0;


	//Identify the type II molecules - those molecules that when changed
	//cause this function to change
	vector <TemplateMolecule *> tmList;
	vector <MoleculeType *> addedMoleculeTypes;

//	cout<<"Now remembering type II molecules..."<<endl;
	bool hasAdded = false;
	for(unsigned int i=0; i<n_varRefs; i++) {

		//Go through each template molecule from each observable, and remember the moleculetypes
		//that we will need to keep track of
		TemplateMolecule **tmHeads=0; int n_tmHeads=0;
		if(varRefScope[i]==-1) {//handle global scopes
			s->getObservableByName(this->varObservableNames[i])->getTemplateMoleculeList(n_tmHeads,tmHeads);
			for(int k=0; k<n_tmHeads; k++) {
				TemplateMolecule::traverse(tmHeads[k],tmList,TemplateMolecule::FIND_ALL);
			}
		} else { //handle local scopes
			this->varLocalObservables[i]->getTemplateMoleculeList(n_tmHeads,tmHeads);
			for(int k=0; k<n_tmHeads; k++) {
				TemplateMolecule::traverse(tmHeads[k],tmList,TemplateMolecule::FIND_ALL);
			}
		}
		//cout<<"traversed obs "<<i<<" and found: "<<tmList.size()<<" templates\n";

		for(unsigned int t=0; t<tmList.size(); t++) {
			MoleculeType *mt = tmList.at(t)->getMoleculeType();

			//Make sure we haven't added this molecule type before
			hasAdded = false;
			for(unsigned int m=0; m<addedMoleculeTypes.size(); m++) {
				if(addedMoleculeTypes.at(m)==mt) {
					hasAdded=true; break;
				}
			}
			if(!hasAdded) {
				addedMoleculeTypes.push_back(mt);
			//	cout<<"remembering: "<<mt->getName()<<endl;
			}
			//else {
			//	cout<<"ignoring: "<<mt->getName()<<endl;
			//}
		}
		tmList.clear();
	}

	//Now actually remember them (and make sure they remember us...)
	n_typeIImolecules = addedMoleculeTypes.size();
	typeII_mol = new MoleculeType * [n_typeIImolecules];
	typeII_localFunctionIndex = new int[n_typeIImolecules];
	for(int m=0; m<n_typeIImolecules; m++) {
		int index = addedMoleculeTypes.at(m)->addLocalFunc_TypeII(this);
		typeII_mol[m]=addedMoleculeTypes.at(m);
		this->typeII_localFunctionIndex[m]=index;
	}

}

// set/get whether this evaluates on complex complex
bool LocalFunction::getEvaluateComplexScope() const {
	return isEverEvaluatedOnSpeciesScope;
};
void LocalFunction::setEvaluateComplexScope( bool val ) {
	isEverEvaluatedOnSpeciesScope=val;
	if ( !system->getEvaluateComplexScopedLocalFunctions() && val ) {
		// warn user that complex-scoped evaluations are disabled.
		cout<<"Warning! LocalFunction argument has complex scope, but complex-scoped local functions"<<endl;
		cout<<"  are disabled. Remove '-nocslf' argument to enable complex-scoped evaluation!"<<endl;
	}
};


void LocalFunction::prepareForSimulation(System *s) {

	//Finally, we can create the local function
	try {
		const string expression = normalizeTimeExpression(this->parsedExpression);
		p=FuncFactory::create();
		if (expression != this->parsedExpression) {
			p->DefineVar("time", s->getCurrentTimePointer());
			s->setHasTimeDependentFunctions(true);
		}

		//Give the local observable to the function so it can be used
		for(unsigned int i=0; i<n_varRefs; i++) {
			if(this->varRefScope[i]==-1) { //for global variables, use the global observable
				s->getObservableByName(this->varObservableNames[i])->addReferenceToMyself(this->varRefNames[i],p);
			} else { //for local observables, use this function's observable
				this->varLocalObservables[i]->addReferenceToMyself(this->varRefNames[i],p);
			}
		}

		//Set the constant values
		for(unsigned int i=0; i<this->n_params; i++) {
			p->DefineConst(this->paramNames[i],s->getParameter(paramNames[i]));
		}

		//Finally, we can set the expression
		p->SetExpr(expression);

	//Catch anything that goes astray
	} catch (mu::Parser::exception_type &e) {
		cout<<"Error creating local function "<<name<<" in class LocalFunction!!  This is what happened:"<<endl;
		cout<< "  "<<e.GetMsg() << endl;
		cout<<"Quitting."<<endl;
		exit(1);
	}
}


double LocalFunction::getValue(Molecule *m, int scope)
{
	//cout<<"getting local function value: "<<this->nicename<<endl;
	//cout<<"using molecule: "<<m->getUniqueID()<<" with scope: "<<scope<<endl;

	if(scope==LocalFunction::SPECIES) {
		//cout<<"Species scope"<<endl;
		for(int ti=0; ti<n_typeImolecules; ti++) {
			//cout << "this molecule has type: " << m->getMoleculeTypeName() << endl;
			//cout << "current typeI_mol is: " << typeI_mol[ti]->getName() << endl;
			if(m->getMoleculeType()==typeI_mol[ti]) {
				return m->getLocalFunctionValue(typeI_localFunctionIndex[ti]);
			}
		}
		LocalFunctionException lfe;
		lfe.setType1_Mol(typeI_mol, n_typeImolecules);
		throw lfe;

	} else if(scope==LocalFunction::MOLECULE) {
		//cout<<"Molecule scope."<<endl;

		//For each of our variables
		int matches = 0;
		for(unsigned int i=0; i<n_varRefs; i++) {
			if(varLocalObservables[i]!=0) {   //If it is local
				if(varLocalObservables[i]->getType()==Observable::MOLECULES) {
					varLocalObservables[i]->clear();  //clear it first
					matches = varLocalObservables[i]->isObservable(m);
					for(int k=0; k<matches; k++) {
						varLocalObservables[i]->straightAdd();
					}
				} else {
					cerr<<"Error in LocalFunction::evaluateOn()! cannot handle Species observable when"<<endl;
					cerr<<"evaluating on a single molecule."<<endl;
					exit(1);
				}
			}
		}


		//Recalculate the function
		double newValue = FuncFactory::Eval(p);
		//cout<<"*"<<this->name<<" "<<newValue<<"\n";
		// bngsim: a value taken afresh, as evaluateOn takes one
		if (readsGlobalObservable && system) system->noteGlobalLocalFunctionEvaluated();
		return newValue;


	} else {
		cout<<"Internal error in LocalFunction::evaluateOn()! trying to evaluate a function with unknown scope."<<endl;
		exit(1);

	}

	cout<<"Internal error in LocalFunction::evaluateOn()! Trying to evaluate a function with unknown scope."<<endl;
	return -1;

}



//This only accepts one molecule, because there can only be one argument
//if we can have multiple arguments, this must be extended to have an
//array of molecules (as in a composite function evaluation)
double LocalFunction::evaluateOn(Molecule *m, int scope) {
	if (readsGlobalObservable && system) system->noteGlobalLocalFunctionEvaluated();  // bngsim

	//cout<<"evaluating local function: "<<this->nicename<<endl;
	//this->printDetails(m->getMoleculeType()->getSystem());
	//cout<<"using molecule: "<<m->getUniqueID()<<" with scope: "<<scope<<endl;

	if(scope==LocalFunction::SPECIES) {

		if(!isEverEvaluatedOnSpeciesScope) {
			return this->evaluateOn(m, LocalFunction::MOLECULE);
		}

		if(!system->getEvaluateComplexScopedLocalFunctions()) {
			return 0;
		}

		molList.clear();
		m->traverseBondedNeighborhood(molList,ReactionClass::NO_LIMIT);
		return this->evaluateOn(m, molList);

	} else if(scope==LocalFunction::MOLECULE) {
		//cout<<"evaluating on Molecule scope."<<endl;


		int matches = 0;
		for(unsigned int i=0; i<n_varRefs; i++) {
			if(varLocalObservables[i]!=0) {   //If it is local
				if(varLocalObservables[i]->getType()==Observable::MOLECULES) {
					varLocalObservables[i]->clear();  //clear it first
					matches = varLocalObservables[i]->isObservable(m);
					for(int k=0; k<matches; k++) {
						varLocalObservables[i]->straightAdd();
					}
				} else {
					cerr<<"Error in LocalFunction::evaluateOn()! cannot handle Species observable when"<<endl;
					cerr<<"evaluating on a single molecule."<<endl;
					exit(1);
				}
			}
		}

		//Recalculate the function

		double newValue = FuncFactory::Eval(p);
		//cout<<this->name<<" "<<newValue<<"\n";

		//Update the function values
		for(int ti=0; ti<n_typeImolecules; ti++) {
			if(m->getMoleculeType()==typeI_mol[ti]) {
				m->setLocalFunctionValue(newValue,this->typeI_localFunctionIndex[ti]);
				m->updateDORRxnValues();
			}
		}

		//cout<<name<<" "<<newValue<<"\n";
	//	this->printDetails(m->getMoleculeType()->getSystem());
		return newValue;


	} else {
		cout<<"Internal error in LocalFunction::evaluateOn()! trying to evaluate a function with unknown scope."<<endl;
		exit(1);

	}

	return -1;
}

double LocalFunction::evaluateOn(Molecule *m, const list <Molecule *> &members) {
	if (readsGlobalObservable && system) system->noteGlobalLocalFunctionEvaluated();  // bngsim
	if(!isEverEvaluatedOnSpeciesScope) {
		return this->evaluateOn(m, LocalFunction::MOLECULE);
	}

	if(!system->getEvaluateComplexScopedLocalFunctions()) {
		return 0;
	}

	//First, clear out all the observables
	for(unsigned int i=0; i<n_varRefs; i++) {
		if(varLocalObservables[i]!=0) {
			varLocalObservables[i]->clear();
		}
	}

	//recompute the observables over the members, counting a {MatchOnce}
	//pattern once (issue #163)
	for(unsigned int i=0; i<n_varRefs; i++) {
		if(varLocalObservables[i]!=0) {   //If it is local

			//If the observable is of type MOLECULES
			if(varLocalObservables[i]->getType()==Observable::MOLECULES) {
				int matches = static_cast<MoleculesObservable *>(varLocalObservables[i])->countMatches(members);
				varLocalObservables[i]->straightAdd(matches);
			}
			//If the observables is of a different type
			else {
				cerr<<"Error in LocalFunction::evaluateOn()! cannot handle this observable type when"<<endl;
				cerr<<"evaluating on a connected component."<<endl;
				exit(1);
			}
		}
	}

	//evaluate the function
	double newValue = FuncFactory::Eval(p);


	//Here we have to notify the type I molecules that this function has changed
	//Update the molecules (Type I) that needed this function evaluated...
	for(list<Molecule *>::const_iterator memberIter=members.begin(); memberIter!=members.end(); memberIter++) {
		for(int ti=0; ti<n_typeImolecules; ti++) {
			if((*memberIter)->getMoleculeType()==typeI_mol[ti]) {
				(*memberIter)->setLocalFunctionValue(newValue,this->typeI_localFunctionIndex[ti]);
				(*memberIter)->updateDORRxnValues();
			}
		}
	}

	//cout<<"*"<<this->name<<" "<<newValue<<"\n";
	return newValue;
}

//This version accepts a complex and evaluates the LocalFunction with SPECIES scope.
double LocalFunction::evaluateOn(Complex *c) {
	if (readsGlobalObservable && system) system->noteGlobalLocalFunctionEvaluated();  // bngsim

	if (!isEverEvaluatedOnSpeciesScope) {
		// If this is a molecule-scoped function, we still might want to update
		// all molecules in the complex if this was called.
		double val = 0;
		for ( molIter = (c->complexMembers).begin(); molIter!=(c->complexMembers).end(); ++molIter) {
			val = this->evaluateOn((*molIter), LocalFunction::MOLECULE);
		}
		return val;
	}

	if(!system->getEvaluateComplexScopedLocalFunctions()) {
		return 0;
	}

	//First, clear out all the observables
	for(unsigned int i=0; i<n_varRefs; i++) {
		if (varLocalObservables[i]!=0) {
			varLocalObservables[i]->clear();
		}
	}

	//recompute the observables over the complex, counting a {MatchOnce}
	//pattern once (issue #163)
	for(unsigned int i=0; i<n_varRefs; i++) {
		if(varLocalObservables[i]!=0) {
			//If the observable is of type MOLECULES
			if(varLocalObservables[i]->getType()==Observable::MOLECULES) {
				int matches = static_cast<MoleculesObservable *>(varLocalObservables[i])->countMatches(c->complexMembers);
				varLocalObservables[i]->straightAdd(matches);
			}
			//If the observables is of a different type
			else {
				cerr<<"Error in LocalFunction::evaluateOn()! cannot handle Species observable when"<<endl;
				cerr<<"evaluating on a single molecule."<<endl;
				exit(1);
			}
		}
	}

	//evaluate the function
	double newValue = FuncFactory::Eval(p);

	//Here we have to notify the type I molecules that this function has changed
	//Update the molecules (Type I) that needed this function evaluated...
	for (molIter=(c->complexMembers).begin(); molIter!=(c->complexMembers).end(); ++molIter) {
		for(int ti=0; ti<n_typeImolecules; ti++) {
			if ((*molIter)->getMoleculeType()==typeI_mol[ti]) {
				(*molIter)->setLocalFunctionValue(newValue,this->typeI_localFunctionIndex[ti]);
				(*molIter)->updateDORRxnValues();
			}
		}
	}
	return newValue;
}


//Recompute this function's cached value on every molecule that can carry it.
//Called when a system observable this function reads has changed, so cached
//type-II values (and the DOR rate factors derived from them) follow the
//observable instead of going stale (ruleworld/nfsim#104).
void LocalFunction::refreshTypeIIValues() {
	// A system observable this function reads has changed, so every molecule
	// that carries the function's value (a type I molecule) needs a new value.
	// Visit the type I molecules themselves: a complex that holds no molecule
	// the local observable counts (no type II molecule) still carries a value
	// that depends on the system observable (ruleworld/nfsim#195).
	set <int> refreshedComplexes;
	for(int i=0; i<n_typeImolecules; i++) {
		MoleculeType *mt = typeI_mol[i];
		if(mt==0) continue;
		for(int m=0; m<mt->getMoleculeCount(); m++) {
			Molecule *mol = mt->getMolecule(m);
			if(mol==0 || !mol->isAlive()) continue;
			if(isEverEvaluatedOnSpeciesScope && system->isUsingComplex()) {
				// One evaluation updates every type I molecule of the complex.
				int complexId = mol->getComplexID();
				if(complexId>=0 && !refreshedComplexes.insert(complexId).second) continue;
			}
			this->evaluateOn(mol, isEverEvaluatedOnSpeciesScope ?
					LocalFunction::SPECIES : LocalFunction::MOLECULE);
		}
	}
}


LocalFunction::~LocalFunction() {

	delete [] argNames;
	delete [] paramNames;


	for(unsigned int i=0; i<n_varRefs; i++) {
		delete varLocalObservables[i];
	}

	delete [] varRefNames;
	delete [] varObservableNames;
	delete [] varRefScope;
	delete [] varLocalObservables;
	delete [] typeII_mol;
	delete [] typeII_localFunctionIndex;
	delete [] typeI_mol;
	delete [] typeI_localFunctionIndex;


	if(p!=NULL) delete p;
}




/*void LocalFunction::setEvaluationLevel(int eLevel) {

	if(eLevel<0 || eLevel>1) {
		cout<<"Error when setting evaluation level of function: "<<getNiceName();
		cout<<"\nEvaluation level given was:"<<eLevel<<" but currently only supports levels of 0 or 1."<<endl;
		exit(1);
	}

	this->evaluationLevel = eLevel;
}*/


//This function is generally called by a DOR reaction class once the
//DOR reaction class has established that the value of this function
//is required for some moleculetype...
void LocalFunction::addTypeIMoleculeDependency(MoleculeType *mt) {

	//First, make sure we haven't added this bad boy yet
	for(int i=0; i<this->n_typeImolecules; i++) {
		if(typeI_mol[i]==mt) return;
	}

	//First, add myself to the moleculeType
	int index = mt->addLocalFunc_TypeI(this);
	this->typeI_mol[this->n_typeImolecules]=mt;
	this->typeI_localFunctionIndex[this->n_typeImolecules]=index;
	this->n_typeImolecules++;
}

/*
int LocalFunction::getIndexOfTypeIFunctionValue(Molecule *m) {

	for(int i=0; i<this->n_typeImolecules; i++) {
		if(typeI_mol[i]==m->getMoleculeType()) return this->typeI_localFunctionIndex[i];
	}
	cout<<"Error when getting the index of a Type I function value in LocalFunction:"<<endl;
	cout<<"Could not find the molecule type: '"<<m->getMoleculeType()->getName()<<"' as a type I molecule of this function: "<<this->getNiceName()<<endl;
	exit(1);
}
*/


void LocalFunction::updateParameters(System *s)
{
	cout<<"Updating parameters for function: "<<name<<endl;
	for(unsigned int i=0; i<n_params; i++) {
		p->DefineConst(paramNames[i],s->getParameter(paramNames[i]));
	}
}

void LocalFunction::printDetails(System *s)
{
	cout<<"Local Function: "+this->nicename+"\n";
	cout<<" = "<<this->originalExpression<<endl;
	cout<<" parsed expression = "<<this->parsedExpression<<endl;
	cout<<" ever evaluated on complex scope? "<<isEverEvaluatedOnSpeciesScope <<endl;

	cout<<"   -Variable References:"<<endl;
	for(unsigned int i=0; i<n_varRefs; i++) {
		if(varRefScope[i]==-1) {
			cout<<"         "<<varObservableNames[i]<<" (scope=global): ";
			cout<<s->getObservableByName(varRefNames[i])->getCount()<<endl;
		} else {
			cout<<"         "<<varObservableNames[i]<<" (scope=";
			cout<<argNames[varRefScope[i]]<<") last evaluated to: ";
			cout<<varLocalObservables[i]->getCount()<<endl;
		}
	}

	if(n_params>0) {
		cout<<"   -Constant Parameters:"<<endl;
		for(unsigned int i=0; i<n_params; i++) {
			cout<<"         "<<paramNames[i]<<" = " << s->getParameter(paramNames[i])<<endl;
		}
	}

	cout<<"   -Type II Molecules (this function depends on these molecules):"<<endl;
	for(unsigned int i=0; i<this->n_typeIImolecules; i++) {
		cout<<"         "<<typeII_mol[i]->getName()<<endl;
	}

	cout<<"   -Type I Molecules (molecules in a dor rxn that depend on this function):"<<endl;
	for(int i=0; i<n_typeImolecules; i++) {
		cout<<"         "<<typeI_mol[i]->getName()<<endl;
	}


	if(p!=0)
		cout<<"   Function last evaluated to: "<<FuncFactory::Eval(p)<<endl;
}
