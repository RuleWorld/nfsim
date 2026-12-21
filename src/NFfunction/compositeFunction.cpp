/*
 * compositeFunction.cpp
 *
 *  Created on: Dec 4, 2008
 *      Author: msneddon
 */

#include "NFfunction.hh"
#include <algorithm>
#include <cctype>
#include <stdexcept>


using namespace std;
using namespace NFcore;
using namespace mu;

namespace {

bool matchFunctionCallAt(const std::string &expr,
                         std::string::size_type sPos,
                         std::string::size_type nameLen,
                         std::string::size_type &openPar,
                         std::string::size_type &closePar) {
	if (sPos > 0 && (std::isalnum(static_cast<unsigned char>(expr[sPos - 1])) ||
	                 expr[sPos - 1] == '_')) {
		return false;
	}
	std::string::size_type afterName = sPos + nameLen;
	while (afterName < expr.size() &&
	       std::isspace(static_cast<unsigned char>(expr[afterName]))) {
		++afterName;
	}
	if (afterName >= expr.size() || expr[afterName] != '(') {
		return false;
	}
	openPar = afterName;
	closePar = expr.find_first_of(')', openPar);
	return closePar != std::string::npos && closePar > openPar;
}

} // namespace


CompositeFunction::CompositeFunction(System *s,
					string name,
					string expression,
					vector <string> &functions,
					vector <string> &argNames,
					vector <string> &paramNames)
{

	this->name = name;
	this->originalExpression=expression;
	this->parsedExpression="";


	this->n_params=paramNames.size();
	this->paramNames = new string[n_params];
	for(unsigned int i=0; i<n_params; i++) {
		this->paramNames[i]=paramNames.at(i);
	}

	this->n_args=argNames.size();
	this->argNames=new string[n_args];
	for(unsigned int i=0; i<n_args; i++) {
		this->argNames[i]=argNames.at(i);
	}


	this->n_allFuncs=functions.size();
	allFuncNames = new string[n_allFuncs];
	for(unsigned int i=0; i<n_allFuncs; i++) {
		this->allFuncNames[i] = functions.at(i);
	}

	p=0;
	this->sysPtr = NULL;

	// These arrays are populated by finalizeInitialization(). A function that
	// is destroyed before finalization (as in the System unit tests) must not
	// leave the destructor deleting uninitialized pointers.
	this->n_gfs = 0;
	this->gfNames = NULL;
	this->gfs = NULL;
	this->gfValues = NULL;
	this->n_cfs = 0;
	this->cfNames = NULL;
	this->cfs = NULL;
	this->cfValues = NULL;
	this->n_lfs = 0;
	this->lfNames = NULL;
	this->lfs = NULL;
	this->n_reactantCounts = 0;
	this->reactantCount = NULL;
	this->n_refLfs = 0;
	this->refLfInds = NULL;
	this->refLfRefNames = NULL;
	this->refLfScopes = NULL;
	this->refLfValues = NULL;

	// AS-2021
	this->fileFunc = false;
	this->interpolationMethod = "linear";
	this->currInd = 0;
	this->dataLen = 0;
	this->counter = NULL;
	this->funcPtr = NULL;
	this->ctrType = "";
	this->ctrName = "";
	this->counterParamName = "";
	// AS-2021
}
CompositeFunction::~CompositeFunction()
{
	delete [] allFuncNames;

	delete [] argNames;
	delete [] paramNames;

	delete [] gfNames;
	delete [] gfs;
	delete [] gfValues;

	delete [] cfNames;
	delete [] cfs;
	delete [] cfValues;

	delete [] lfNames;
	delete [] lfs;

	delete [] refLfInds;
	delete [] refLfRefNames;
	delete [] refLfScopes;
	delete [] refLfValues;

	delete [] reactantCount;

	if(p!=NULL) delete p;

}


void CompositeFunction::setGlobalObservableDependency(ReactionClass *r, System *s) {

	for(int i=0; i<this->n_gfs; i++) {
		GlobalFunction *gf=gfs[i];

		for(int vr=0; vr<gf->getNumOfVarRefs(); vr++) {
			if(gf->getVarRefType(vr)=="Observable" || gf->getVarRefType(vr)=="MoleculeObservable" || gf->getVarRefType(vr)=="SpeciesObservable") {
				Observable *obs = s->getObservableByName(gf->getVarRefName(vr));
				obs->addDependentRxn(r);
			} else {
				cerr<<"When creating a FunctionalRxnClass of name: "+r->getName()+" you provided a function that\n";
				cerr<<"depends on an observable type that I can't yet handle! (which is "+gf->getVarRefType(vr)+"\n";
				cerr<<"try using type: 'MoleculeObservable' for now.\n";
				cerr<<"quiting..."<<endl; exit(1);
			}
		}
	}

	for(int i=0; i<this->n_cfs; i++) {
		cfs[i]->setGlobalObservableDependency(r, s);
	}
	for(const auto &ref : refCfs) {
		if (ref.cf != nullptr) {
			ref.cf->setGlobalObservableDependency(r, s);
		}
	}
}

//call this immediately after you have read in all the functions, but before preparing for the simulation
//or reading in reactions
void CompositeFunction::finalizeInitialization(System *s)
{
	//first, find the global functions by name
	vector <GlobalFunction *> gf_tempVector;
	for(unsigned int i=0; i<n_allFuncs; i++) {
		GlobalFunction *gf=s->getGlobalFunctionByName(allFuncNames[i]);
		if(gf!=0) gf_tempVector.push_back(gf);
	}

	this->n_gfs = gf_tempVector.size();
	this->gfNames = new string[n_gfs];
	this->gfValues = new double[n_gfs];
	this->gfs = new GlobalFunction * [n_gfs];
	for(int i=0; i<n_gfs; i++) {
		gfNames[i] = gf_tempVector.at(i)->getName();
		gfValues[i] = 0;
		gfs[i] = gf_tempVector.at(i);
	}

	// Find referenced zero-argument and argument-taking composite functions (#200).
	vector <CompositeFunction *> cf_tempVector;
	vector <CompositeFunction *> argCf_tempVector;
	for(unsigned int i=0; i<n_allFuncs; i++) {
		CompositeFunction *cf = s->getCompositeFunctionByName(allFuncNames[i]);
		if(cf != 0 && cf != this) {
			if (cf->getNumOfArgs() == 0) {
				cf_tempVector.push_back(cf);
			} else if (cf->getNumOfArgs() > 0 &&
			           s->getLocalFunctionByName(allFuncNames[i]) == 0) {
				argCf_tempVector.push_back(cf);
			}
		}
	}

	this->n_cfs = cf_tempVector.size();
	this->cfNames = new string[n_cfs];
	this->cfValues = new double[n_cfs];
	this->cfs = new CompositeFunction * [n_cfs];
	for(int i=0; i<n_cfs; i++) {
		cfNames[i] = cf_tempVector.at(i)->getName();
		cfValues[i] = 0;
		cfs[i] = cf_tempVector.at(i);
	}


	//now the local functions...
	vector <LocalFunction *> lf_tempVector;
	for(unsigned int i=0; i<n_allFuncs; i++) {
		LocalFunction *lf=s->getLocalFunctionByName(allFuncNames[i]);
		if(lf!=0) lf_tempVector.push_back(lf);
	}

	this->n_lfs = lf_tempVector.size();
	this->lfNames = new string[n_lfs];
	this->lfs = new LocalFunction * [n_lfs];
	for(int i=0; i<n_lfs; i++) {
		lfNames[i] = lf_tempVector.at(i)->getName();
		lfs[i] = lf_tempVector.at(i);
	}






	//Now we have to do the dirty work of parsing out the function expression
	//so that we can properly get at the variables and functions we need
	this->parsedExpression=originalExpression;

	//First
	for(int f=0; f<n_gfs; f++) {
		string::size_type sPos=parsedExpression.find(gfNames[f]);
		for( ; sPos!=string::npos; sPos=parsedExpression.find(gfNames[f],sPos+1)) {
			string::size_type openPar = string::npos;
			string::size_type closePar = string::npos;
			if(matchFunctionCallAt(parsedExpression, sPos, gfNames[f].size(), openPar, closePar)) {
				string inBetween = parsedExpression.substr(openPar+1,closePar-openPar-1);
				NFutil::trim(inBetween);
				if(inBetween.size()==0) {
					parsedExpression.replace(openPar,closePar-openPar+1,"");
				}
			}
		}
	}

	for(int f=0; f<n_cfs; f++) {
		string::size_type sPos=parsedExpression.find(cfNames[f]);
		for( ; sPos!=string::npos; sPos=parsedExpression.find(cfNames[f],sPos+1)) {
			string::size_type openPar = string::npos;
			string::size_type closePar = string::npos;
			if(matchFunctionCallAt(parsedExpression, sPos, cfNames[f].size(), openPar, closePar)) {
				string inBetween = parsedExpression.substr(openPar+1,closePar-openPar-1);
				NFutil::trim(inBetween);
				if(inBetween.size()==0) {
					parsedExpression.replace(openPar,closePar-openPar+1,"");
				}
			}
		}
	}

//	cout<<"now the expression is: "<<parsedExpression<<endl;


	///////// do the same for local functions here (can be a bit tricky, because different
	///////// composite functions will have different numbers of arguments
	vector <int> lfIndexValues;
	vector <string> lfReferenceName;
	vector <int> lfScope;


	for(int f=0; f<n_lfs; f++) {
		string::size_type sPos=parsedExpression.find(lfNames[f]);
		for( ; sPos!=string::npos; sPos=parsedExpression.find(lfNames[f],sPos+1)) {
			string::size_type openPar = string::npos;
			string::size_type closePar = string::npos;
			if(matchFunctionCallAt(parsedExpression, sPos, lfNames[f].size(), openPar, closePar)) {
				string possibleArg = parsedExpression.substr(openPar+1,closePar-openPar-1);
				NFutil::trim(possibleArg);

				for(unsigned int a=0; a<n_args; a++) {

					if(possibleArg==argNames[a]) {

						string identifier = "_"+argNames[a];
						parsedExpression.replace(openPar,closePar-openPar+1,identifier);

						bool found = false;
						for(unsigned int x=0; x<lfIndexValues.size(); x++) {
							if(lfReferenceName.at(x)==(lfNames[f]+identifier)){
								found=true;
							}
						}
						if(!found) {
							lfIndexValues.push_back(f);
							lfReferenceName.push_back(lfNames[f]+identifier);
							lfScope.push_back(a);
						}

						break; //break cause we're done with this scope...
					}
				}
			}
		}
	}



	this->n_refLfs=lfIndexValues.size();
	this->refLfInds = new int[n_refLfs];
	this->refLfRefNames = new string[n_refLfs];
	this->refLfScopes = new int[n_refLfs];
	this->refLfValues = new double[n_refLfs];

	for(unsigned int i=0; i<lfIndexValues.size(); i++) {
		this->refLfInds[i]=lfIndexValues.at(i);
		this->refLfRefNames[i]=lfReferenceName.at(i);
		this->refLfScopes[i] = lfScope.at(i);
		this->refLfValues[i]=0;
	}

	// Bind argument-taking nested CompositeFunction calls (e.g. f(x) calling g(x)).
	refCfs.clear();
	for (CompositeFunction *argCf : argCf_tempVector) {
		const string &cfName = argCf->getName();
		const int expectedArgs = argCf->getNumOfArgs();
		if (expectedArgs <= 0) continue;
		string::size_type sPos = parsedExpression.find(cfName);
		for (; sPos != string::npos; sPos = parsedExpression.find(cfName, sPos + 1)) {
			string::size_type openPar = string::npos;
			string::size_type closePar = string::npos;
			if (!matchFunctionCallAt(parsedExpression, sPos, cfName.size(), openPar, closePar)) {
				continue;
			}
			const string inside = parsedExpression.substr(openPar + 1, closePar - openPar - 1);
			vector<int> callScopes;
			string identifier;
			bool argsValid = true;
			size_t tokStart = 0;
			while (tokStart <= inside.size()) {
				const size_t comma = inside.find(',', tokStart);
				string part = (comma == string::npos)
					? inside.substr(tokStart)
					: inside.substr(tokStart, comma - tokStart);
				NFutil::trim(part);
				int matchedScope = -1;
				for (unsigned int a = 0; a < n_args; ++a) {
					if (part == argNames[a]) {
						matchedScope = static_cast<int>(a);
						break;
					}
				}
				if (matchedScope < 0) {
					argsValid = false;
					break;
				}
				callScopes.push_back(matchedScope);
				identifier += "_" + argNames[matchedScope];
				if (comma == string::npos) break;
				tokStart = comma + 1;
			}
			if (argsValid && static_cast<int>(callScopes.size()) == expectedArgs) {
				parsedExpression.replace(openPar, closePar - openPar + 1, identifier);
				const string refName = cfName + identifier;
				const bool exists = std::any_of(refCfs.begin(), refCfs.end(),
					[&](const RefComposite &existing) { return existing.refName == refName; });
				if (!exists) {
					refCfs.push_back(RefComposite{argCf, refName, std::move(callScopes), 0.0});
				}
			}
		}
	}



	// Parse out the ability to get reactant counts in composite reactions


	int maxReactantIndex = 0;
	string::size_type sPos=parsedExpression.find("reactant_");
	for( ; sPos!=string::npos; sPos=parsedExpression.find("reactant_",sPos+1)) {
		// Only the name reactant_N, not a longer name that holds it (kreactant_2,
		// reactant_2k).
		if(sPos>0 && (isalnum(static_cast<unsigned char>(parsedExpression[sPos-1])) ||
				parsedExpression[sPos-1]=='_')) {
			continue;
		}
		if(sPos+10<parsedExpression.size() &&
				isdigit(static_cast<unsigned char>(parsedExpression[sPos+9])) &&
				(isalpha(static_cast<unsigned char>(parsedExpression[sPos+10])) ||
				parsedExpression[sPos+10]=='_')) {
			continue;
		}
		string::size_type openPar = parsedExpression.find_first_of('(',sPos);
		string::size_type closePar = parsedExpression.find_first_of(')',sPos);
		if(openPar!=string::npos && closePar!=string::npos) {
			if(closePar>openPar) { //if we got here, we found a valid parenthesis to look at
				string inBetween = parsedExpression.substr(openPar+1,closePar-openPar-1);
				NFutil::trim(inBetween);
				if(inBetween.size()==0) {
					parsedExpression.replace(openPar,closePar-openPar+1,"");
				}
			}
		}

		string numOneDigit = parsedExpression.substr(sPos+9,1);
		string numTwoDigits = parsedExpression.substr(sPos+9,2);
		NFutil::trim(numTwoDigits);



		int iOneDigit;
		try {
			iOneDigit = NFutil::convertToInt(numOneDigit);
		} catch (std::runtime_error e) {
			cerr<<"When referencing a reactant, you must include the reactant number"<<endl;
			cerr<<e.what()<<endl;
			exit(1);
		}

		bool isTwoDigitNumber = true;
		if(numTwoDigits.size()<2) {
			isTwoDigitNumber = false;
		} else {
			try {
				NFutil::convertToInt(numTwoDigits);
			} catch (std::runtime_error e) {
				isTwoDigitNumber = false;
			}
		}

		if(isTwoDigitNumber) {
			cerr<<"When referencing a reactant, you can only reference reactant numbers up to 9."<<endl;
			exit(1);
		}

		if(iOneDigit>maxReactantIndex) maxReactantIndex = iOneDigit;
	}




	this->n_reactantCounts = maxReactantIndex;
	reactantCount = new double[n_reactantCounts];
	for(int r=0; r<n_reactantCounts; r++) {
		reactantCount[r]=0;
	}

}

int CompositeFunction::getNumOfArgs() const {
	return this->n_args;
}
string CompositeFunction::getArgName(int aIndex) const {
	return this->argNames[aIndex];
}



void CompositeFunction::updateParameters(System *s)
{
	for(unsigned int i=0; i<n_params; i++) {
		p->DefineConst(paramNames[i],s->getParameter(paramNames[i]));
	}
}

void CompositeFunction::prepareForSimulation(System *s)
{
	try {
		const string expression = normalizeTimeExpression(this->parsedExpression);
		p=FuncFactory::create();
		if (expression != this->parsedExpression) {
			p->DefineVar("time", s->getCurrentTimePointer());
			s->setHasTimeDependentFunctions(true);
		}
		for(int f=0; f<n_gfs; f++) {
			p->DefineVar(gfNames[f],&gfValues[f]);
		}
		for(int f=0; f<n_cfs; f++) {
			p->DefineVar(cfNames[f],&cfValues[f]);
		}

		//Define local function variables here...
		for(int f=0; f<this->n_refLfs; f++) {
			p->DefineVar(refLfRefNames[f],&refLfValues[f]);
		}
		for(auto &ref : refCfs) {
			p->DefineVar(ref.refName, &ref.value);
		}

		for(unsigned int i=0; i<n_params; i++) {
			p->DefineConst(paramNames[i],s->getParameter(paramNames[i]));
		}

		for(int r=0; r<n_reactantCounts; r++) {
			string reactantStr = "reactant_"+NFutil::toString((r+1));
			p->DefineVar(reactantStr,&reactantCount[r]);
		}

		if (this->fileFunc && !this->ctrName.empty()) {
			p->DefineConst(this->ctrName, 0.0);
		}

		p->SetExpr(expression);
	}
	catch (mu::Parser::exception_type &e)
	{
		cout<<"Error preparing function "<<name<<" in class CompositeFunction!!  This is what happened:"<<endl;
		cout<< "  "<<e.GetMsg() << endl;
		cout<<"Quitting."<<endl;
		exit(1);
	}


//	exit(0);
}


void CompositeFunction::printDetails(System *s) {

	cout<<"Composite Function: '"<< this->name << "()'"<<endl;
	cout<<" = "<<this->originalExpression<<endl;
	cout<<" parsed expression = "<<this->parsedExpression<<endl;
	cout<<"   -Function References:"<<endl;
	cout<<"looping over funcs, n funcs: "<<n_gfs<<endl;
	for(int f=0; f<n_gfs; f++) {
		// AS-2021
		if (gfs[f]->fileFunc==true) {
			gfs[f]->fileUpdate();
		} 
		// AS-2021
		gfValues[f]=FuncFactory::Eval(gfs[f]->p);
		cout<<"         global function: "<<gfNames[f]<<" = "<<gfValues[f]<<endl;

		gfs[f]->printDetails(s);
	}
	for(int f=0; f<n_lfs; f++) {
		cout<<"         local function: "<<lfs[f]->getNiceName()<<endl;
	}


	if(n_args>0) {
		cout<<"   -Arguments:"<<endl;
		for(unsigned int a=0; a<n_args; a++)
			cout<<"         "<<argNames[a]<<endl;
	}

	if(n_params>0) {
		cout<<"   -Constant Parameters:"<<endl;
		for(unsigned int i=0; i<n_params; i++) {
			cout<<"         "<<paramNames[i]<<" = " << s->getParameter(paramNames[i])<<endl;
		}
	}

	if(p!=0) {
		// AS-2021
		if (this->fileFunc==true) {
			this->fileUpdate();
		}
		// AS-2021
		cout<<"   Function last evaluated to: "<<FuncFactory::Eval(p)<<endl;
	}
		



}



void CompositeFunction::addTypeIMoleculeDependency(MoleculeType *mt, const int *argScope) {

	for(int i=0; i<n_lfs; i++) {
		// add typeI dependency, which means this local function influences
		//  the propensity of some DOR reaction for which mt is the head template molecule.
		lfs[i]->addTypeIMoleculeDependency(mt);
	}
	// bngsim: a DOR reaction keeps this function's value on each molecule, and
	// computes it again only when a local function it reads is evaluated on
	// that molecule. A global function it reads that reads an observable or is
	// a table over one, or a table counter of its own that is an observable or
	// a function, changes with no reaction on the molecule, so mark its local
	// functions to be refreshed whenever an observable changes
	// (LocalFunction::refreshTypeIIValues), as one that reads a global
	// observable itself is (ruleworld/nfsim#104). fB(x)*g() with
	// g() = 1+0.01*MAB, and fB(x)*tfun(..., MAB), had kept the value g and the
	// table had when the molecule last reacted. One that reads only parameters
	// changes only with them, and a parameter update evaluates every local
	// function again (System::updateSystemWithNewParameters).
	// bngsim: since v2.0.2 a function can call another (ruleworld/nfsim#200),
	// so the count can be read in a function this one calls, as in fB(x)*c()
	// with c() = 2*g(), and the local functions can sit in one it calls, as in
	// h(x)*g() with h(x) = 2*fB(x). Both kept stale values too.
	if(readsChangingGlobal() && markLocalFunctionsForRefresh()) {
		mt->getSystem()->noteGlobalDependentLocalFunction();
		notesEvaluationTo = mt->getSystem();
		// bngsim: and the counts that change them, so a change to one walks
		// those local functions (System::refreshDirtyGlobalLocalFunctions).
		markCountsReadForRefresh(mt->getSystem());
	}
	// enable complex-scoped evaluation for each local function that is read
	// with species scope.  refLfScopes[r] is the index of the argument that
	// reference r reads, not a scope, and r is not an index into lfs.
	for(int r=0; r<n_refLfs; r++) {
		if ( argScope[refLfScopes[r]]==LocalFunction::SPECIES ) {
			lfs[refLfInds[r]]->setEvaluateComplexScope( true );
		}
	}
	for (const auto &ref : refCfs) {
		if (ref.cf != nullptr) {
			vector<int> subScope;
			subScope.reserve(ref.scopes.size());
			for (int scIdx : ref.scopes) {
				subScope.push_back(argScope[scIdx]);
			}
			ref.cf->addTypeIMoleculeDependency(mt, subScope.data());
		}
	}
}


bool CompositeFunction::readsChangingGlobal() const {
	if(ctrType=="Observable" || ctrType=="Function") return true;
	for(int f=0; f<n_gfs; f++)
		if(gfs[f]->getNumOfVarRefs()>0 || gfs[f]->getCtrType()=="Observable") return true;
	for(int f=0; f<n_cfs; f++)
		if(cfs[f]->readsChangingGlobal()) return true;
	for(const auto &ref : refCfs)
		if(ref.cf != nullptr && ref.cf->readsChangingGlobal()) return true;
	return false;
}


bool CompositeFunction::markLocalFunctionsForRefresh() {
	bool marked = n_lfs>0;
	for(int i=0; i<n_lfs; i++)
		lfs[i]->markDependsOnGlobalObservable();
	for(const auto &ref : refCfs)
		if(ref.cf != nullptr && ref.cf->markLocalFunctionsForRefresh()) marked = true;
	return marked;
}


void CompositeFunction::markCountsReadForRefresh(System *s) {
	for(int f=0; f<n_gfs; f++)
		gfs[f]->markObservablesReadByLocalFunction(s);
	if(ctrObservable) ctrObservable->markReadByLocalFunction();
	if(ctrType=="Function" && funcPtr) funcPtr->markObservablesReadByLocalFunction(s);
	for(int f=0; f<n_cfs; f++)
		cfs[f]->markCountsReadForRefresh(s);
	for(const auto &ref : refCfs)
		if(ref.cf != nullptr) ref.cf->markCountsReadForRefresh(s);
}


bool CompositeFunction::readsLocalFunction() const {
	if(n_lfs>0) return true;
	for(const auto &ref : refCfs)
		if(ref.cf != nullptr && ref.cf->readsLocalFunction()) return true;
	return false;
}


void CompositeFunction::refuseCallCycle(vector <const CompositeFunction *> &path,
		set <const CompositeFunction *> &checked) const {
	if(checked.count(this)) return;
	auto onPath = std::find(path.begin(), path.end(), this);
	if(onPath != path.end()) {
		string chain;
		for(auto it = onPath; it != path.end(); ++it) chain += (*it)->name + " -> ";
		throw std::runtime_error("the function " + name + " calls itself (" + chain + name + ")");
	}
	path.push_back(this);
	for(int f=0; f<n_cfs; f++)
		cfs[f]->refuseCallCycle(path, checked);
	for(const auto &ref : refCfs)
		if(ref.cf != nullptr) ref.cf->refuseCallCycle(path, checked);
	path.pop_back();
	checked.insert(this);
}


double CompositeFunction::evaluateOn(Molecule **molList, int *scope, int *curReactantCounts, int n_reactants) {

	// bngsim: the global functions are read afresh here
	if (notesEvaluationTo) notesEvaluationTo->noteGlobalLocalFunctionEvaluated();

	//1 evaluate all global functions
	for(int f=0; f<n_gfs; f++) {
		// AS-2021
		if (gfs[f]->fileFunc==true) {
			gfs[f]->fileUpdate();
		}
		// AS-2021
		gfValues[f]=FuncFactory::Eval(gfs[f]->p);
	}

	for(int f=0; f<n_cfs; f++) {
		cfValues[f]=cfs[f]->evaluateOn(molList,scope,curReactantCounts,n_reactants);
	}

	//2 evaluate all local functions
	if (!refCfs.empty()) {
		if (molList != 0 && scope != 0) {
			for (auto &ref : refCfs) {
				vector<Molecule *> argMols;
				vector<int> argScs;
				argMols.reserve(ref.scopes.size());
				argScs.reserve(ref.scopes.size());
				for (int scIdx : ref.scopes) {
					argMols.push_back(molList[scIdx]);
					argScs.push_back(scope[scIdx]);
				}
				try {
					ref.value = ref.cf->evaluateOn(argMols.data(), argScs.data(), curReactantCounts, n_reactants);
				} catch (LocalFunctionException &lfe) {
					if (!ref.scopes.empty()) lfe.setIndex(ref.scopes.front());
					throw lfe;
				}
			}
		} else {
			cout<<"Error evaluating composite function: "<<name<<endl;
			cout<<"This function depends on local functions, but you gave no molecules"<<endl;
			cout<<"or scope when calling this function.  Time to quit."<<endl;
			exit(1);
		}
	}
	
	if(n_lfs>0) {

		if(molList!=0 && scope!=0) {

			for(int i=0; i<n_refLfs; i++) {
				try{
					this->refLfValues[i] = this->lfs[refLfInds[i]]->getValue(molList[refLfScopes[i]],scope[refLfScopes[i]]);
				}
				catch (LocalFunctionException &lfe){
					//the parameter that we sent in is incorrect
					lfe.setIndex(i);
					throw lfe;
				}
			}

		} else {

			cout<<"Error evaluating composite function: "<<name<<endl;
			cout<<"This function depends on local functions, but you gave no molecules"<<endl;
			cout<<"or scope when calling this function.  Time to quit."<<endl;
			exit(1);
		}

	}


	//3 update reactant counts as need be. NFinput refuses a rule with fewer
	// reactants than the rate law reads, so this is a caller's error.
	if(n_reactants<this->n_reactantCounts || (this->n_reactantCounts>0 && curReactantCounts==0)) {
		throw std::runtime_error("Composite function '"+this->name+"' reads reactant_"
			+NFutil::toString(this->n_reactantCounts)+"() but was given "
			+NFutil::toString(n_reactants)+" reactant count(s).");
	}
	for(int r=0; r<n_reactantCounts; r++) {
		reactantCount[r]=curReactantCounts[r];
	}


	// cout<<"evaluating composite function: "<<name<<endl;
	// AS-2021
	if (this->fileFunc==true) {
		this->fileUpdate();
	} 
	// AS-2021
	return FuncFactory::Eval(p);
	//evaluate this function
}

// AS-2021
void CompositeFunction::loadParamFile(const string& filePath)
{
	string callerName = this->name + " in class CompositeFunction";
	NFutil::TimeSeries ts = NFutil::loadTimeSeries(filePath, callerName);
	this->data.push_back(ts.time);
	this->data.push_back(ts.values);
}

void CompositeFunction::addFunctionPointer(GlobalFunction *fPtr) {
	this->ctrType = "Function";
	this->funcPtr = fPtr;
}

void CompositeFunction::addCounterPointer(double *count) {
	this->ctrType = "Observable";
	this->counter = count;
}

void CompositeFunction::setCtrName(const string& name) {
	this->ctrName = name;
}

void CompositeFunction::setInterpolationMethod(const string& method) {
	string normalized = method;
	std::transform(normalized.begin(), normalized.end(), normalized.begin(),
		[](unsigned char c) { return static_cast<char>(std::tolower(c)); });
	if (normalized.empty()) normalized = "linear";
	if (normalized != "linear" && normalized != "step") {
		cerr<<"Error preparing function "<<name<<" in class CompositeFunction!!"<<endl;
		cerr<<"Unsupported TFUN interpolation method '"<<method<<"'."<<endl;
		cerr<<"Quitting."<<endl;
		exit(1);
	}
	this->interpolationMethod = normalized;
}

void CompositeFunction::setCounterFromTime(System *s) {
	this->addSystemPointer(s);
}

void CompositeFunction::setCounterFromParameter(System *s, string paramName) {
	this->ctrType = "Parameter";
	this->sysPtr = s;
	this->counterParamName = paramName;
}

void CompositeFunction::addSystemPointer(System *s) {
	this->ctrType = "System";
	this->sysPtr = s;
}

void CompositeFunction::enableFileDependency(const string& filePath, const string& method) {
	try {
		this->loadParamFile(filePath);
	} catch (exception const & e) {
			throw std::runtime_error("Error preparing function " + name + " in class CompositeFunction!!\n" + std::string(e.what()));
	};
	// we just want to keep a record of this
	this->filePath = filePath;
	// this sets it up so that this function knows it's supposed
	// to be pulling values from a file
	this->fileFunc = true;
	// initialize internal index
	this->currInd = 0;
	// pull data lenght so we can reuse it
	this->dataLen = data[0].size();
	// set interpolation method if specified
	if (!method.empty()) {
		this->setInterpolationMethod(method);
	}
}

void CompositeFunction::enableInlineDependency(
	const vector<double> &xs,
	const vector<double> &ys,
	const string& method)
{
	this->data.clear();
	this->data.push_back(xs);
	this->data.push_back(ys);
	this->filePath = "<inline>";
	this->fileFunc = true;
	this->setInterpolationMethod(method);
	this->currInd = 0;
	this->dataLen = static_cast<int>(xs.size());
}

double CompositeFunction::getCounterValue() {
	double ctrVal = 0.0;
	if (ctrType == "Function") {
		if (this->funcPtr == NULL) {
			cerr<<"Error preparing function "<<name<<" in class CompositeFunction!!"<<endl;
			cerr<<"Function TFUN counter pointer is null."<<endl;
			cerr<<"Quitting."<<endl;
			exit(1);
		}
		ctrVal = FuncFactory::Eval(this->funcPtr->p);
	} else if (ctrType == "Observable") {
		if (this->counter == NULL) {
			cerr<<"Error preparing function "<<name<<" in class CompositeFunction!!"<<endl;
			cerr<<"Observable TFUN counter pointer is null."<<endl;
			cerr<<"Quitting."<<endl;
			exit(1);
		}
		ctrVal = (*counter);
	} else if (ctrType == "System") {
		if (this->sysPtr == NULL) {
			cerr<<"Error preparing function "<<name<<" in class CompositeFunction!!"<<endl;
			cerr<<"System TFUN counter pointer is null."<<endl;
			cerr<<"Quitting."<<endl;
			exit(1);
		}
		ctrVal = this->sysPtr->getCurrentTime();
	} else if (ctrType == "Parameter") {
		if (this->sysPtr == NULL || this->counterParamName.empty()) {
			cerr<<"Error preparing function "<<name<<" in class CompositeFunction!!"<<endl;
			cerr<<"Parameter TFUN counter is not configured."<<endl;
			cerr<<"Quitting."<<endl;
			exit(1);
		}
		ctrVal = this->sysPtr->getParameter(counterParamName);
	} else {
		cerr<<"Error preparing function "<<name<<" in class CompositeFunction!!"<<endl;
		cerr<<"TFUN counter type '"<<ctrType<<"' is not supported."<<endl;
		cerr<<"Quitting."<<endl;
		exit(1);
	}
	return ctrVal;
}
void CompositeFunction::fileUpdate() {
	if (data.size() < 2 || data[0].size() == 0) {
		cerr << "Error in function " << this->name << " in class CompositeFunction!!" << endl;
		cerr << "Data for file update is empty or malformed." << endl;
		cerr << "Quitting." << endl;
		exit(1);
	}

	double ctrVal = this->getCounterValue();
	double y = tfun_interpolate_value(data[0], data[1], interpolationMethod, ctrVal);
	p->DefineConst(ctrName, y);
	return;
}
// AS-2021
