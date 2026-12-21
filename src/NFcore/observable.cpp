#include <iostream>
#include "observable.hh"


using namespace std;
using namespace NFcore;





Observable::Observable(string name)
{
	this->obsName = name;
	this->n_templates= 0;
	this->templateMolecules = 0;
	this->n_dependentRxns=0;
	this->dependentRxns= new ReactionClass *[n_dependentRxns];
	this->count=0;
	this->type=Observable::NO_TYPE;
	this->system=0;
	this->readByLocalFunction=false;
}

Observable::~Observable()
{
	delete [] dependentRxns;
	delete [] templateMolecules;

	this->n_templates = 0;
	this->templateMolecules = 0;
	this->n_dependentRxns = 0;
	this->dependentRxns = 0;
}

void Observable::add()
{
	count++;
	updateDependentReactions();
}

/* add multiple new matches to an observable (rather than call 'add' a bunch of times --justin */
/* useful for counters! */
void Observable::add( int n_matches )
{
	count += n_matches;
	updateDependentReactions();
}


void Observable::straightAdd()
{
	count++;
}

void Observable::straightAdd(int n_matches)
{
	count += n_matches;
}

void Observable::subtract()
{
	if(count==0){
		cerr << "Error in observable count!! Removing from an empty observable!"
		     << "Observable named: " << obsName << "\n";
		exit(1);
	}

	count--;
	updateDependentReactions();
}

/* Remove multiple matches fron an observable (rather than call 'subtract' a bunch of times --justin */
/* Necessary to make counters fast! */
void Observable::subtract( int n_matches )
{
	if (count - n_matches < 0)
	{
		cerr << "Error in observable count!! Removing " << n_matches << " matches will result in a negative match count!"
		     << "Observable named: " << obsName << "\n";
		exit(1);
	}

	count -= n_matches;
	updateDependentReactions();
}

void Observable::straightSubtract()
{
	count--;
}

void Observable::straightSubtract(int n_matches)
{
	count -= n_matches;
}

void Observable::updateDependentReactions()
{
	// bngsim: only a count a local function reads, outside its argument or
	// through a composite rate law, can change the value it keeps
	// (System::refreshDirtyGlobalLocalFunctions).
	if (system != 0 && readByLocalFunction)
		system->noteFunctionReadCountChanged();
	System *s = n_dependentRxns > 0
			? templateMolecules[0]->getMoleculeType()->getSystem() : 0;
	for (int r=0; r<n_dependentRxns; r++)
	{
		/* During a firing this count is of no state the system is in: the
		 * rate is computed when the firing's products are counted again
		 * (issue #115). */
		if (s->holdFiringPropensityUpdate(dependentRxns[r]))
			continue;
		double old_a = dependentRxns[r]->get_a();
		double new_a = dependentRxns[r]->update_a();
		s->update_A_tot(
				dependentRxns[r], old_a, new_a);
	}
}



void Observable::getTemplateMoleculeList(int &n_templates, TemplateMolecule **&tmList)
{
	n_templates = this->n_templates;
	tmList = this->templateMolecules;
}
// AS-2021
void Observable::addReferenceToGlobalFunction(GlobalFunction *f) {
	f->addCounterPointer(&count);
	f->setCounterObservable(this);  // bngsim
}
void Observable::addReferenceToCompositeFunction(CompositeFunction *f) {
	f->addCounterPointer(&count);
	f->setCounterObservable(this);  // bngsim
}
// AS-2021
void Observable::addReferenceToMyself(mu::Parser *p)
{
	p->DefineVar(obsName,&count);
}
void Observable::addReferenceToMyself(string referenceName, mu::Parser *p)
{
	// bngsim: only a local function's parser reads a count under another name:
	// its own observables, through the argument, and one it reads outside it.
	readByLocalFunction=true;
	p->DefineVar(referenceName,&count);
}
void Observable::addDependentRxn(ReactionClass *r)
{
	//cout<<"Observable: "<<this->obsName<<" adding dependent rxn: "<<r->getName()<< "\n";
	//cout<<"n dependent rxns: "<<n_dependentRxns<< "\n";
	ReactionClass ** newDepRxns = new ReactionClass * [n_dependentRxns+1];
	for(int i=0; i<n_dependentRxns; i++) {
		newDepRxns[i] = dependentRxns[i];
	}
	newDepRxns[n_dependentRxns] = r;
	delete [] dependentRxns;
	dependentRxns = newDepRxns;
	n_dependentRxns++;
	r->markReadsObservable();
}




///////////////////////////////////////////////////////////////////////////////////////////////



MoleculesObservable::MoleculesObservable(string name, TemplateMolecule *tm) :
	Observable(name)
{
	n_templates=1;
	templateMolecules = new TemplateMolecule * [n_templates];
	templateMolecules[0]=tm;

	this->relation = nullptr;
	this->quantity = nullptr;
	this->hasStoichiometricConstraints = false;

	this->matchOnce = nullptr;
	this->hasMatchOncePattern = false;

	this->type=Observable::MOLECULES;
}
MoleculesObservable::MoleculesObservable(string name, vector <TemplateMolecule *> &tmList) :
	Observable(name)
{
	n_templates=tmList.size();
	templateMolecules = new TemplateMolecule * [n_templates];
	for(int t=0; t<n_templates; t++) {
		templateMolecules[t] = tmList.at(t);
	}

	this->relation = nullptr;
	this->quantity = nullptr;
	this->hasStoichiometricConstraints = false;

	this->matchOnce = nullptr;
	this->hasMatchOncePattern = false;

	this->type=Observable::MOLECULES;

//	cout<<" creating observable "<< name << "\n";
//	if(this->getName()=="CbpTot")
//	{
//		vector <TemplateMolecule *> tms;
//		TemplateMolecule::traverse(tmList.at(0),tms,false);
//		for(int k=0; k<tms.size(); k++)
//		{
//			tms.at(k)->printDetails(cout);
//		}
//		exit(1);
//	}

	//tmList.at(0)->printDetails(cout);
	//tmList.at(0)->printPattern(cout);
	//cout<<"-------------\n"<< "\n";

}

MoleculesObservable::MoleculesObservable(string name, vector <TemplateMolecule *> &tmList, vector <string> &stochRelation, vector <int> &stochQuantity) :
	Observable(name)
{
	n_templates=tmList.size();
	templateMolecules = new TemplateMolecule * [n_templates];
	for(int t=0; t<n_templates; t++) {
		templateMolecules[t] = tmList.at(t);
	}

	relation = new int [n_templates];
	quantity = new int [n_templates];
	hasStoichiometricConstraints = false;

	matchOnce = nullptr;
	hasMatchOncePattern = false;

	for(int t=0; t<n_templates; t++) {
		if(stochRelation.at(t).empty()) {
			relation[t]=NO_RELATION;
			quantity[t]=-1;

		} else if (stochRelation.at(t).compare("==")==0) {
			relation[t]=EQUALS;
			quantity[t]=stochQuantity.at(t);
			hasStoichiometricConstraints = true;

		} else if (stochRelation.at(t).compare("!=")==0) {
			relation[t]=NOT_EQUALS;
			quantity[t]=stochQuantity.at(t);
			hasStoichiometricConstraints = true;

		} else if (stochRelation.at(t).compare(">")==0) {
			relation[t]=GREATER_THAN;
			quantity[t]=stochQuantity.at(t);
			hasStoichiometricConstraints = true;

		} else if (stochRelation.at(t).compare("<")==0) {
			relation[t]=LESS_THAN;
			quantity[t]=stochQuantity.at(t);
			hasStoichiometricConstraints = true;

		} else if (stochRelation.at(t).compare(">=")==0) {
			relation[t]=GREATOR_OR_EQUAL_TO;
			quantity[t]=stochQuantity.at(t);
			hasStoichiometricConstraints = true;

		} else if (stochRelation.at(t).compare("<=")==0) {
			relation[t]=LESS_THAN_OR_EQUAL_TO;
			quantity[t]=stochQuantity.at(t);
			hasStoichiometricConstraints = true;

		} else {
			relation[t]=NO_RELATION;
			quantity[t]=-1;
		}
	}

	this->type=Observable::MOLECULES;
}

MoleculesObservable::~MoleculesObservable()
{
	if(relation) delete [] relation;
	if(quantity) delete [] quantity;
	if(matchOnce) delete [] matchOnce;
}

void MoleculesObservable::setMatchOnce(const vector <bool> &matchOncePerTemplate)
{
	if(matchOnce) delete [] matchOnce;
	matchOnce = new bool [n_templates];
	hasMatchOncePattern = false;
	for(int t=0; t<n_templates; t++) {
		matchOnce[t] = (t < (int)matchOncePerTemplate.size()) && matchOncePerTemplate.at(t);
		if(matchOnce[t]) hasMatchOncePattern = true;
	}
}

int MoleculesObservable::countMatches(const list <Molecule *> &members) const
{
	int total = 0;
	for(int t=0; t<n_templates; t++) {
		const bool isMatchOnce = (matchOnce && matchOnce[t]);
		for(auto molIter=members.begin(); molIter!=members.end(); molIter++) {
			if (isMatchOnce) {
				if ( templateMolecules[t]->compare(*molIter) ) {
					total += (*molIter)->getPopulation();
					break;
				}
			} else {
				const int count = templateMolecules[t]->countMatches(*molIter, &members);
				if (count > 0) {
					total += count * (*molIter)->getPopulation();
				}
			}
		}
	}
	return total;
}


//NOTE:  cloning a molecule DOES NOT clone any dependent reactions.  You will have to
//add that again to this observable, if there are any.  This is the behaviour, because
//observables are generally only cloned in this way for local functions
Observable * MoleculesObservable::clone() {
	vector <TemplateMolecule *> tmList;
	for(int t=0; t<n_templates; t++)
		tmList.push_back(templateMolecules[t]);

	if (hasStoichiometricConstraints) {
		vector <string> stochRelation;
		vector <int> stochQuantity;
		for (int t=0; t<n_templates; t++) {
			if (relation[t] == NO_RELATION) {
				stochRelation.push_back("");
			} else if (relation[t] == EQUALS) {
				stochRelation.push_back("==");
			} else if (relation[t] == NOT_EQUALS) {
				stochRelation.push_back("!=");
			} else if (relation[t] == GREATER_THAN) {
				stochRelation.push_back(">");
			} else if (relation[t] == LESS_THAN) {
				stochRelation.push_back("<");
			} else if (relation[t] == GREATOR_OR_EQUAL_TO) {
				stochRelation.push_back(">=");
			} else if (relation[t] == LESS_THAN_OR_EQUAL_TO) {
				stochRelation.push_back("<=");
			}
			stochQuantity.push_back(quantity[t]);
		}
		MoleculesObservable *mo = new MoleculesObservable(obsName+"_clone", tmList, stochRelation, stochQuantity);
		if(matchOnce) mo->setMatchOnce(vector <bool> (matchOnce, matchOnce+n_templates));
		return mo;
	}

	MoleculesObservable *mo = new MoleculesObservable(obsName+"_clone",tmList);
	if(matchOnce) mo->setMatchOnce(vector <bool> (matchOnce, matchOnce+n_templates));
	return mo;
}

int MoleculesObservable::isObservable(Molecule *m) const
{
	// DEBUG code
	//cout << "MoleculesObservable::isObservable( " << m->getUniqueID() << " )" << "\n";
	//m->printDetails();
	//cout << "observable name: " << obsName << "\n";
	//cout << "number of templates: " << n_templates << "\n";

	int matches = 0;
	for(int t=0; t<n_templates; t++) {
		//cout << "moleculeType: " << (templateMolecules[t]->getMoleculeTypeName()) << "\n";
		//cout << "connected to: " << (templateMolecules[t]->getN_connectedTo()) << "\n";
		//templateMolecules[t]->printDetails();
		// try to get match counts, rather than just a boolean
		//cout<< "\n"<< "\n"<< "\n";
		//cout<<"starting!"<< "\n";

		const int count = templateMolecules[t]->countMatches(m);
		if ( count > 0 ) {
			//cout<<"  adding one"<< "\n";
			matches += count * m->getPopulation();
			//return 1;
		}
		//else { cout<<"  nothing."<< "\n"; }
	}
	//cout << "total_matches: " << matches << "\n";
	return matches;
}

int MoleculesObservable::isObservable(Complex *c) const
{
	// BioNetGen counts a Molecules observable without its patterns'
	// quantifiers, so an observable with a {MatchOnce} pattern is counted
	// without any of them, as the molecule-by-molecule count already is.
	if (!hasStoichiometricConstraints || hasMatchOncePattern) {
		return countMatches(c->complexMembers);
	}

	// Handle stoichiometric observables
	// Check if the complex satisfies the constraints first
	for(int t=0; t<n_templates; t++) {
		int localMatches = 0;
		for(auto molIter=c->complexMembers.begin(); molIter!=c->complexMembers.end(); molIter++) {
			localMatches += templateMolecules[t]->countMatches(*molIter, &(c->complexMembers));
		}

		if(relation[t] != NO_RELATION) {
			bool satisfies = false;
			switch(relation[t]) {
				case EQUALS: satisfies = (localMatches == quantity[t]); break;
				case NOT_EQUALS: satisfies = (localMatches != quantity[t]); break;
				case GREATER_THAN: satisfies = (localMatches > quantity[t]); break;
				case LESS_THAN: satisfies = (localMatches < quantity[t]); break;
				case GREATOR_OR_EQUAL_TO: satisfies = (localMatches >= quantity[t]); break;
				case LESS_THAN_OR_EQUAL_TO: satisfies = (localMatches <= quantity[t]); break;
			}
			if(!satisfies) return 0; // Complex doesn't meet constraint
		} else {
			if(localMatches == 0) return 0; // If no constraint, need at least 1 match
		}
	}

	// Complex satisfies all constraints, now sum up the matches
	int total = 0;
	for(auto molIter=c->complexMembers.begin(); molIter!=c->complexMembers.end(); molIter++) {
		for(int t=0; t<n_templates; t++) {
			if (templateMolecules[t]->compare(*molIter)) {
				total += isObservable(*molIter);
				break; // Don't double count if multiple templates match
			}
		}
	}
	return total;
}




///////////////////////////////////////////////////////////////////


SpeciesObservable::SpeciesObservable(string name, vector <TemplateMolecule *> &tmList, vector <string> &stochRelation, vector <int> &stochQuantity) :
	Observable(name)
{
	n_templates=tmList.size();
	templateMolecules = new TemplateMolecule * [n_templates];
	for(int t=0; t<n_templates; t++) {
		templateMolecules[t] = tmList.at(t);
	}


	relation = new int [n_templates];
	quantity = new int [n_templates];
	for(int t=0; t<n_templates; t++) {
		if(stochRelation.at(t).empty()) {
			relation[t]=NO_RELATION;
			quantity[t]=-1;

		} else if (stochRelation.at(t).compare("==")==0) {
			relation[t]=EQUALS;
			quantity[t]=stochQuantity.at(t);

		} else if (stochRelation.at(t).compare("!=")==0) {
			relation[t]=NOT_EQUALS;
			quantity[t]=stochQuantity.at(t);

		} else if (stochRelation.at(t).compare(">")==0) {
			relation[t]=GREATER_THAN;
			quantity[t]=stochQuantity.at(t);

		} else if (stochRelation.at(t).compare("<")==0) {
			relation[t]=LESS_THAN;
			quantity[t]=stochQuantity.at(t);

		} else if (stochRelation.at(t).compare(">=")==0) {
			relation[t]=GREATOR_OR_EQUAL_TO;
			quantity[t]=stochQuantity.at(t);

		} else if (stochRelation.at(t).compare("<=")==0) {
			relation[t]=LESS_THAN_OR_EQUAL_TO;
			quantity[t]=stochQuantity.at(t);

		} else {
			relation[t]=NO_RELATION;
			quantity[t]=-1;
		}
	}

	this->type=Observable::SPECIES;
}

SpeciesObservable::~SpeciesObservable()
{
	delete [] relation;
	delete [] quantity;
}


//NOTE:  cloning a molecule DOES NOT clone any dependent reactions.  You will have to
//add that again to this observable, if there are any.  This is the behaviour, because
//observables are generally only cloned in this way for local functions
Observable * SpeciesObservable::clone() {
	vector <TemplateMolecule *> tmList;
	cout<<"in clone species observable, this is not yet updated to handle stoch observables.  fix me."<< "\n";
	exit(1);
	for(int t=0; t<n_templates; t++)
		tmList.push_back(templateMolecules[t]);
	return 0; //new SpeciesObservable(obsName+"_clone",tmList);
}

int SpeciesObservable::isObservable(Molecule *m) const
{
	cerr<<"Comparing a Species observable '"<<obsName<<"' to a molecule!"<< "\n";
	cerr<<"You can only compare Species observable to a complexes!  Quitting."<< "\n";
	exit(1);

}

int SpeciesObservable::isObservable(Complex *c) const
{
	int matches = 0;
	for(int t=0; t<n_templates; t++) {
		if(relation[t]==NO_RELATION) {
			for(c->molIter=c->complexMembers.begin(); c->molIter!=c->complexMembers.end();c->molIter++) {
				//For each template, we only have to find one match, then we match for sure.
				if ( templateMolecules[t]->compare(*(c->molIter)) ) {
					matches += (*(c->molIter))->getPopulation();
					break;
				}
			}
		}

		//Handle stoichiometric observables
		else {
			// The templates of one pattern (its equivalent-site permutations,
			// #198) are consecutive and share a term group: count the matches of
			// all of them, then test the condition once.
			const bool grouped = ((int)termGroupIds.size() == n_templates);
			int last = t;
			if(grouped) {
				while(last+1 < n_templates && termGroupIds[last+1] == termGroupIds[t]) last++;
			}
			int localMatches = 0;
			for(int k=t; k<=last; k++) {
				for(c->molIter=c->complexMembers.begin(); c->molIter!=c->complexMembers.end();c->molIter++) {
					if(templateMolecules[k]->compare(*(c->molIter)) ) {
						localMatches++;
					}
				}
			}
			t = last;

			// reset iterator to beginning
			c->molIter = c->complexMembers.begin();
			
			// safeguard against empty complexMembers list
			if (c->molIter != c->complexMembers.end()) {
				if(relation[t]==EQUALS) {
					if(localMatches==quantity[t]) matches += (*(c->molIter))->getPopulation();

				} else if(relation[t]==NOT_EQUALS) {
					if(localMatches!=quantity[t]) matches += (*(c->molIter))->getPopulation();

				} else if(relation[t]==GREATER_THAN) {
					if(localMatches>quantity[t])  matches += (*(c->molIter))->getPopulation();

				} else if(relation[t]==LESS_THAN) {
					if(localMatches<quantity[t])  matches += (*(c->molIter))->getPopulation();

				} else if(relation[t]==GREATOR_OR_EQUAL_TO) {
					if(localMatches>=quantity[t]) matches += (*(c->molIter))->getPopulation();

				} else if(relation[t]==LESS_THAN_OR_EQUAL_TO) {
					if(localMatches<=quantity[t]) matches += (*(c->molIter))->getPopulation();

				}
			}
		}
	}
	return matches;
}
