



#include "reaction.hh"
#include <array>
#include <cmath>
#include <functional>
#include <unordered_map>
#include <unordered_set>


using namespace std;
using namespace NFcore;

namespace {

// Return true iff at least one reactant tuple passes reactant filters and
// molecularity.  Used by TotalRate rules so that propensity is zero when no
// valid match exists (and never thinned by null-event rejections, #199).
bool hasValidMultiReactantTuple(
	TransformationSet *ts, ReactantList **reactantLists,
	unsigned int nReactants, const bool *isPop, const int *identicalPopCorr)
{
	if (ts == nullptr || reactantLists == nullptr || nReactants == 0) return false;
	for (unsigned int r = 0; r < nReactants; ++r) {
		if (reactantLists[r] == nullptr || reactantLists[r]->size() <= 0) return false;
		if (isPop[r]) {
			const int pop = reactantLists[r]->getPopulation() - identicalPopCorr[r];
			if (pop <= 0) return false;
		}
	}
	const bool checkReactant = ts->hasReactantFilters();

	// Fast path for bimolecular rules without product-side molecularity checks:
	// lazily probe in O(1) best case and deduplicate tested slot-0 keys.
	if (nReactants == 2 && !ts->hasProductSideChecks()) {
		const bool byComplex = ts->getComplexBookkeeping();
		ReactantList *rl0 = reactantLists[0];
		ReactantList *rl1 = reactantLists[1];
		const int sz0 = rl0->size();
		const int sz1 = rl1->size();
		std::unordered_set<int> triedKeys0;
		MappingSet *pair[2] = {nullptr, nullptr};
		for (int i = 0; i < sz0; ++i) {
			MappingSet *ms0 = rl0->getMappingSetByIndex(static_cast<unsigned int>(i));
			if (ms0 == nullptr || ms0->getNumOfMappings() == 0) continue;
			Mapping *m0 = ms0->get(0);
			if (m0 == nullptr || m0->getMolecule() == nullptr) continue;
			Molecule *mol0 = m0->getMolecule();
			if (checkReactant && !ts->checkReactantFilters(0, mol0)) continue;
			const int key0 = byComplex ? mol0->getComplexID() : mol0->getUniqueID();
			if (i > 0 && !triedKeys0.insert(key0).second) continue;
			if (i == 0) triedKeys0.insert(key0);
			pair[0] = ms0;
			for (int j = 0; j < sz1; ++j) {
				MappingSet *ms1 = rl1->getMappingSetByIndex(static_cast<unsigned int>(j));
				if (ms1 == nullptr || ms1->getNumOfMappings() == 0) continue;
				Mapping *m1 = ms1->get(0);
				if (m1 == nullptr || m1->getMolecule() == nullptr) continue;
				Molecule *mol1 = m1->getMolecule();
				if (checkReactant && !ts->checkReactantFilters(1, mol1)) continue;
				pair[1] = ms1;
				if (ts->checkMolecularity(pair)) return true;
			}
		}
		return false;
	}

	vector<MappingSet *> tuple(nReactants, nullptr);
	std::function<bool(unsigned int)> search = [&](unsigned int r) -> bool {
		if (r == nReactants) {
			return ts->checkMolecularity(tuple.data());
		}
		ReactantList *rl = reactantLists[r];
		const int sz = rl->size();
		for (int i = 0; i < sz; ++i) {
			MappingSet *ms = rl->getMappingSetByIndex(static_cast<unsigned int>(i));
			if (ms == nullptr || ms->getNumOfMappings() == 0) continue;
			Mapping *m0 = ms->get(0);
			if (m0 == nullptr || m0->getMolecule() == nullptr) continue;
			if (checkReactant && !ts->checkReactantFilters(static_cast<int>(r), m0->getMolecule())) continue;
			tuple[r] = ms;
			if (search(r + 1)) return true;
		}
		return false;
	};
	return search(0);
}

} // namespace




FunctionalRxnClass::FunctionalRxnClass(string name, GlobalFunction *gf, TransformationSet *transformationSet, System *s) :
	BasicRxnClass(name,1,"",transformationSet,s)
{
	this->reactionType = ReactionClass::OBS_DEPENDENT_RXN;
	this->cf=0;
	this->gf=gf;
	for(int vr=0; vr<gf->getNumOfVarRefs(); vr++) {
		if(gf->getVarRefType(vr)=="Observable") {
			Observable *obs = s->getObservableByName(gf->getVarRefName(vr));
			obs->addDependentRxn(this);
		} else {
			cerr<<"When creating a FunctionalRxnClass of name: "+name+" you provided a function that\n";
			cerr<<"depends on an observable type that I can't yet handle! (which is "+gf->getVarRefType(vr)+"\n";
			cerr<<"try using type: 'MoleculeObservable' for now.\n";
			cerr<<"quiting..."<<endl; exit(1);
		}
	}
}

FunctionalRxnClass::FunctionalRxnClass(string name, CompositeFunction *cf, TransformationSet *transformationSet, System *s) :
	BasicRxnClass(name,1, "", transformationSet,s)
{
	this->reactionType = ReactionClass::OBS_DEPENDENT_RXN;
	this->gf=0;
	this->cf=cf;
	this->cf->setGlobalObservableDependency(this,s);
}


FunctionalRxnClass::~FunctionalRxnClass() {};

double FunctionalRxnClass::update_a() {
	if (useRuleMonkey) {
		a = exactRuleMonkey_a();
		return a;
	}
	//cout<<"udpating a"<<endl;
	if(this->onTheFlyObservables==false) {
		cerr<<"Warning!!  You have on the fly observables turned off, but you are using functional\n";
		cerr<<"reactions which depend on observables.  Therefore, you cannot turn off onTheFlyObservables!\n";
		cerr<<"exiting now."<<endl;
		exit(1);
	}



	//	cout<<"here"<<endl;
	if(gf!=0) {
	//	cout<<"in here"<<endl;
		// AS-2021
		if(gf->fileFunc==true) {
			gf->fileUpdate();
		}
		// AS-2021
		a=FuncFactory::Eval(gf->p);
	} else if(cf!=0) {
		if (reactantCountBuffer.size() != n_reactants) {
			reactantCountBuffer.resize(n_reactants);
		}
		for(unsigned int r=0; r<n_reactants; r++) {
			reactantCountBuffer[r] = (int)getReactantCount(r);
		}
		int *reactantCountsPtr = (n_reactants > 0) ? &reactantCountBuffer[0] : 0;
		a=cf->evaluateOn(0,0, reactantCountsPtr, n_reactants);
	//	cout<<"and here"<<endl;
	} else {
		cout<<"Error!  Functional rxn is not properly initialized, but is being used!"<<endl;
		exit(1);
	}

	a *= this->volumeConversionFactor;

	// Scale by baseRate, exactly as BasicRxnClass/DORRxnClass/DOR2RxnClass do.
	// A FunctionalRxnClass is constructed with baseRate=1 and never routes
	// through setBaseRate(), so this factor is the reaction center symmetry
	// correction and nothing else.  Without it a symmetric rule with a
	// functional rate fires at 1/symmetryFactor times its intended rate.
	//
	// Not under TotalRate, though.  The symmetry factor corrects a counting
	// problem -- a reactant pattern with a non-trivial automorphism matches the
	// same reaction more than once -- and TotalRate states the whole propensity
	// of the rule outright, so there is no count to correct.  It has to be
	// skipped here rather than where the factor is folded into baseRate:
	// NFinput calls setTotalRateFlag() well after both this class' constructor
	// and setBaseRate(), so totalRateFlag is still false at both of those
	// points and a guard placed there would never fire.
	if (!this->totalRateFlag)
	{	a *= this->baseRate;   }

	if(a<0) {
		cout<<"Warning!!  The function you provided for functional rxn: '"<<name<<"' evaluates\n";
		cout<<"to a value less than zero!  You cannot have a negative propensity (here "<<a<<")!\n";
		cout<<"here is the offending function: \n";
		// A rate law that is a function call in an expression (k*f()) is a
		// CompositeFunction, and gf is null for it: printing gf crashed here.
		// The evaluation above has already refused a reaction with neither.
		if (gf != 0)
			gf->printDetails(this->system);
		else
			cf->printDetails(this->system);
		cout<<"\nhere is the offending reaction: \n";
		this->printDetails();
		cout<<"\n\nquitting."<<endl;
		exit(1);
	}


	// check here for the total rate flag - if this is set to true, then
	// use the rate exactly as given by the function, but if it is false,
	// then we have to multiply here by the reactant counts
	if(!this->totalRateFlag) {
		for(unsigned int i=0; i<n_reactants; i++)
			a*=(double)getCorrectedReactantCount(i);
	}
	else if (a > 0.0)
	{
		if (!hasValidTotalRateMatch()) {
			a = 0.0;
		}
	}
	
	return a;
}

void FunctionalRxnClass::printDetails() const {

	string trate = "off";
	if(this->totalRateFlag) trate = "on";

	if(gf!=0) {
		// AS-2021
		if (gf->fileFunc==true) {
			gf->fileUpdate();
		}
		// AS-2021
		cout<<"ReactionClass: " << name <<"  ( baseFunction="<<gf->getNiceName()<<"="<<FuncFactory::Eval(gf->p)<<",  a="<<a<<", fired="<<fireCounter<<" times, TotalRate="<<trate<<" )"<<endl;
	} else if(cf!=0) {
		int * reactantCounts = new int[this->n_reactants];
		for(unsigned int r=0; r<n_reactants; r++) {
			reactantCounts[r]=getReactantCount(r);
		}
		double value=cf->evaluateOn(0,0, reactantCounts, n_reactants);
		delete [] reactantCounts;
		cout<<"ReactionClass: " << name <<"  ( baseFunction="<<cf->getName()<<"="<<value<<",  a="<<a<<", fired="<<fireCounter<<" times, TotalRate="<<trate<<" )"<<endl;

	}

	for(unsigned int r=0; r<n_reactants; r++)
	{
		cout<<"      -"<< this->reactantTemplates[r]->getMoleculeTypeName();
		cout<<"	(count="<< this->getReactantCount(r) <<")."<<endl;
	}
	if(n_reactants==0)
		cout<<"      >No Reactants: so this rule either creates new species or does nothing."<<endl;
}









MMRxnClass::MMRxnClass(string name, double kcat, double Km, TransformationSet *transformationSet,System *s,
		string kcatParameterName, string KmParameterName) :
	BasicRxnClass(name,1,"",transformationSet,s)
{
	this->Km = Km;
	this->kcat = kcat;
	this->sFree=0;
	this->kcatParameterName = kcatParameterName;
	this->KmParameterName = KmParameterName;
	if(n_reactants!=2) {
		cerr<<"You have tried to create a reaction with a Michaelis-Menten rate law (named: '"+name+"'\n')";
		cerr<<"but you don't have the correct number of reactants!  Michaelis-Menten reactions require\n";
		cerr<<"exactly 2 reactants.  A substrate (always given first) and an enzyme (always given second)\n";
		cerr<<"Read your tutorial next time... now I will quit."<<endl;
		exit(1);
	}
}
MMRxnClass::~MMRxnClass() {};

// kcat and Km are held apart from the base rate, which for this class carries
// only the symmetry factor and has no parameter name, so the base class refresh
// leaves them as they were read at load. Read them again from their parameters
// (reactant compartment volume conversion lives in volumeConversionFactor and
// is refreshed by refreshReactantVolumeFactor()).
void MMRxnClass::resetBaseRateFromSystemParamter() {
	ReactionClass::resetBaseRateFromSystemParamter();
	if (!kcatParameterName.empty()) kcat = system->getParameter(kcatParameterName);
	if (!KmParameterName.empty()) Km = system->getParameter(KmParameterName);
	update_a();
}

double FunctionalRxnClass::exactRuleMonkey_a()
{
	if(this->onTheFlyObservables==false) {
		cerr<<"Warning!!  You have on the fly observables turned off, but you are using functional\n";
		cerr<<"reactions which depend on observables.  Therefore, you cannot turn off onTheFlyObservables!\n";
		cerr<<"exiting now."<<endl;
		exit(1);
	}

	double rate = 0.0;
	if(gf!=0) {
		if(gf->fileFunc==true) {
			gf->fileUpdate();
		}
		rate = FuncFactory::Eval(gf->p);
	} else if(cf!=0) {
		if (reactantCountBuffer.size() != n_reactants) {
			reactantCountBuffer.resize(n_reactants);
		}
		for(unsigned int r=0; r<n_reactants; r++) {
			reactantCountBuffer[r] = (int)getReactantCount(r);
		}
		int *reactantCountsPtr = (n_reactants > 0) ? &reactantCountBuffer[0] : 0;
		rate = cf->evaluateOn(0,0, reactantCountsPtr, n_reactants);
	} else {
		cout<<"Error!  Functional rxn is not properly initialized, but is being used!"<<endl;
		exit(1);
	}

	rate *= this->volumeConversionFactor;
	if (!this->totalRateFlag) {
		rate *= this->baseRate;
	}

	if (!std::isfinite(rate) || rate < 0.0) {
		cerr<<"Error: RuleMonkey mode refused invalid rate ("<<rate<<") for functional rxn '"<<name<<"'."<<endl;
		exit(1);
	}

	if (this->totalRateFlag) {
		if (rate > 0.0 && !hasValidTotalRateMatch()) {
			return 0.0;
		}
		return rate;
	}

	return rate * ruleMonkeyCombinationCount();
}

double MMRxnClass::exactRuleMonkey_a()
{
	// Match RuleMonkey 3.x (compute_propensity MM branch):
	//   - Apply symmetry_factor to the transformed reactant count (usually S).
	//   - Refuse negative or non-finite Km / kcat.
	//   - Handle the Km == 0 removable singularity as kcat * min(S, E).
	//   - Use the conjugate quadratic form when S - Km - E < 0.
	bool symOnEnzyme = contextCountsPerComplex[0] && !contextCountsPerComplex[1];
	double S = (double)getCorrectedReactantCount(0) * (symOnEnzyme ? 1.0 : this->baseRate);
	double E = (double)getCorrectedReactantCount(1) * (symOnEnzyme ? this->baseRate : 1.0);
	if (S <= 0.0 || E <= 0.0) {
		sFree = 0.0;
		return 0.0;
	}
	if (!std::isfinite(Km) || Km < 0.0 || !std::isfinite(kcat) || kcat < 0.0) {
		cerr<<"Error: RuleMonkey mode refused invalid Michaelis-Menten parameters (kcat="
		    <<kcat<<", Km="<<Km<<") for rxn '"<<name<<"'."<<endl;
		exit(1);
	}
	if (Km == 0.0) {
		sFree = (S > E) ? (S - E) : 0.0;
		return kcat * std::min(S, E) * volumeConversionFactor;
	}
	double b = S - Km - E;
	double q = std::sqrt(b*b + 4.0*Km*S);
	sFree = (b >= 0.0) ? (0.5 * (b + q)) : ((2.0 * Km * S) / (q - b));
	if (Km + sFree <= 0.0) return 0.0;
	return (kcat * sFree * E / (Km + sFree)) * volumeConversionFactor;
}

double MMRxnClass::update_a()
{
	if (useRuleMonkey) {
		a = exactRuleMonkey_a();
		return a;
	}
	// See FunctionalRxnClass::update_a() -- an MMRxnClass is likewise built with
	// baseRate=1 and never calls setBaseRate(), so baseRate carries the reaction
	// center symmetry correction.  BNG emits symmetry_factor with an MM rate law
	// whenever the substrate pattern has a non-trivial automorphism.
	//
	// It belongs on the substrate COUNT, inside the law -- not on the finished
	// propensity.  What the factor corrects is a match multiplicity:
	// getCorrectedReactantCount(0) counts pattern embeddings, and a substrate
	// pattern with a non-trivial automorphism matches each complex more than
	// once, so the law is being handed more substrate than exists.  Michaelis-
	// Menten is not linear in that count, so scaling the finished propensity
	// instead is exact only below saturation; scaling the count is exact
	// everywhere, and the two agree wherever the law is linear.
	//
	// Only the substrate needs it. The enzyme is pure context here -- an MM rule
	// does not transform it -- and BNG's MultScale counts reaction-center
	// automorphisms, so it emits symmetry_factor=1 for an enzyme-side symmetry
	// and this factor is always the substrate's. (NFsim does over-count a
	// symmetric context pattern, but that is a separate defect with no
	// symmetry_factor attached to it; see issue #87.)
	double S = (double)getCorrectedReactantCount(0) * this->baseRate;
	double E = (double)getCorrectedReactantCount(1);
	if (S <= 0.0 || E <= 0.0) {
		sFree = 0.0;
		a = 0.0;
		return a;
	}
	if (Km == 0.0) {
		sFree = (S > E) ? (S - E) : 0.0;
		a = kcat * std::min(S, E) * volumeConversionFactor;
		return a;
	}
	// Free substrate is the non-negative root of sFree^2 - b*sFree - Km*S = 0, b = S-Km-E.
	// The textbook form 0.5*(b + sqrt(b*b + 4*Km*S)) cancels catastrophically when b < 0,
	// and rounds to exactly zero once 4*Km*S drops below about 1e-16*b*b, which silently
	// stops the reaction when Km is small and the enzyme is in excess. The two roots
	// multiply to -Km*S, so the b < 0 case is written as a sum of like-signed quantities.
	// See https://github.com/RuleWorld/bionetgen/issues/323
	double b = S-Km-E;
	double q = sqrt(b*b + 4.0*Km*S);
	sFree = (b>=0.0) ? 0.5*(b+q) : 2.0*Km*S/(q-b);
	if (Km + sFree <= 0.0) {
		a = 0.0;
		return a;
	}
	// Apply reactant compartment conversion (1 / V for bimolecular MM) to the
	// finished propensity rather than folding it into baseRate (which scales S
	// inside the nonlinear saturation law).
	a = (kcat*sFree*E/(Km+sFree)) * volumeConversionFactor;
	return a;
}

void MMRxnClass::printDetails() const {
	cout<<"ReactionClass: " << name <<"  ( Km="<<Km<<", kcat="<<kcat<<",  a="<<a<<", fired="<<fireCounter<<" times )"<<endl;
	for(unsigned int r=0; r<n_reactants; r++)
	{
		cout<<"      -"<< this->reactantTemplates[r]->getMoleculeTypeName();
		cout<<"	(count="<< this->getReactantCount(r) <<")."<<endl;
	}
	if(n_reactants==0)
		cout<<"      >No Reactants: so this rule either creates new species or does nothing."<<endl;
}









/* --- pure context counting, shared by every reaction class ------------------
 *
 * BioNetGen gives a reactant pattern the rule does not transform one reaction
 * instance per matching COMPLEX, however many molecules in that complex match
 * it: every embedding produces the identical reaction, so there is only one.
 * NFsim enumerates matches per molecule, so these collapse the difference.
 * Both read the complex off mapping 0, which for such a reactant is the root
 * molecule placed by the placeholder transform TransformationSet::finalize()
 * adds. */

/* Scratch buffer for the counts below.  These run on the propensity hot path --
 * once per reactant per update_a(), which is millions of calls on a model with a
 * catalytic rule -- so they must not allocate.  A reused vector plus sort beats
 * building a std::set by more than an order of magnitude, and thread_local keeps
 * concurrent sessions from sharing it. */
static thread_local std::vector<int> s_complexScratch;

template <typename Container>
static int distinctComplexesOf(Container *rc, int size)
{
	s_complexScratch.clear();
	if ((int)s_complexScratch.capacity() < size) s_complexScratch.reserve(size);
	for (int i = 0; i < size; ++i) {
		MappingSet *ms = rc->getMappingSetByIndex(i);
		if (ms && ms->getNumOfMappings() > 0) {
			Mapping *mapping = ms->get(0);
			if (mapping && mapping->getMolecule()) {
				s_complexScratch.push_back(mapping->getMolecule()->getComplexID());
			}
		}
	}
	std::sort(s_complexScratch.begin(), s_complexScratch.end());
	return (int)(std::unique(s_complexScratch.begin(), s_complexScratch.end())
	             - s_complexScratch.begin());
}

int NFcore::countDistinctComplexes(ReactantList *rl, const System *sys)
{
	if (!rl->mayShareComplexes()) return rl->size();
	uint64_t topoGen = sys ? sys->getComplexTopologyGeneration() : 0;
	int count = 0;
	if (!(sys && rl->getCachedDistinctComplexCount(topoGen, count))) {
		count = distinctComplexesOf(rl, rl->size());
		if (sys) rl->setCachedDistinctComplexCount(topoGen, count);
	}
	// bngsim: every match in a complex of its own; see mayShareComplexes()
	if (sys && count == rl->size()) rl->noteDistinctComplexes(topoGen);
	return count;
}

int NFcore::countDistinctComplexes(ReactantTree *tree, const System *sys)
{
	if (!tree->mayShareComplexes()) return tree->size();
	uint64_t topoGen = sys ? sys->getComplexTopologyGeneration() : 0;
	int count = 0;
	if (!(sys && tree->getCachedDistinctComplexCount(topoGen, count))) {
		count = distinctComplexesOf(tree, tree->size());
		if (sys) tree->setCachedDistinctComplexCount(topoGen, count);
	}
	// bngsim: every match in a complex of its own; see mayShareComplexes()
	if (sys && count == tree->size()) tree->noteDistinctComplexes(topoGen);
	return count;
}

double NFcore::perComplexRateFactorSum(ReactantTree *tree)
{
	// One representative term per complex.  getRateFactor() is indexed by the
	// same flat array position as getMappingSetByIndex(), so this walks the live
	// entries and keeps the first seen for each complex.
	std::set<int> seen;
	double sum = 0.0;
	int size = tree->size();
	for (int i = 0; i < size; ++i) {
		MappingSet *ms = tree->getMappingSetByIndex(i);
		if (!ms || ms->getNumOfMappings() == 0) continue;
		Mapping *mapping = ms->get(0);
		if (!mapping || !mapping->getMolecule()) continue;
		if (seen.insert(mapping->getMolecule()->getComplexID()).second) {
			sum += tree->getRateFactor(i);
		}
	}
	return sum;
}

void NFcore::collectReactantRepresentatives(ReactantList *rl, bool perComplex,
                                            std::vector<MappingSet*> &out,
                                            std::vector<int> *flatIndices)
{
	out.clear();
	if (flatIndices) flatIndices->clear();
	int size = rl->size();

	// Nothing to collapse: either this reactant is transformed by the rule, or
	// every match sits in a single-molecule complex and one match already is one
	// complex.  Enumerate every live mapping set, exactly as before.
	if (!perComplex || !rl->mayShareComplexes()) {
		for (int i = 0; i < size; ++i) {
			MappingSet *ms = rl->getMappingSetByIndex(i);
			if (ms) {
				out.push_back(ms);
				if (flatIndices) flatIndices->push_back(i);
			}
		}
		return;
	}

	std::set<int> seen;
	for (int i = 0; i < size; ++i) {
		MappingSet *ms = rl->getMappingSetByIndex(i);
		if (!ms || ms->getNumOfMappings() == 0) continue;
		Mapping *mapping = ms->get(0);
		if (!mapping || !mapping->getMolecule()) continue;
		if (seen.insert(mapping->getMolecule()->getComplexID()).second) {
			out.push_back(ms);
			if (flatIndices) flatIndices->push_back(i);
		}
	}
}


void NFcore::pickOncePerComplex(ReactantList *rl, MappingSet *&ms, System *sys)
{
	// countDistinctComplexes() is cached on the topology and on the list, and
	// update_a() has just asked it, so a list whose matches each sit in a
	// complex of their own costs nothing more than pickRandom().
	if (countDistinctComplexes(rl, sys) < rl->size()) {
		static thread_local std::vector<MappingSet*> reps;
		collectReactantRepresentatives(rl, true, reps);
		if (!reps.empty()) {
			ms = reps[sys->getRNG().random_int(0, (int)reps.size())];
			return;
		}
	}
	rl->pickRandom(ms, sys->getRNG());
}

MappingSet *NFcore::pickFromTreeOncePerComplex(ReactantTree *tree, double value)
{
	// The same walk and the same terms as perComplexRateFactorSum().
	static thread_local std::unordered_set<int> seen;
	seen.clear();
	MappingSet *last = 0;
	double cum = 0.0;
	int size = tree->size();
	for (int i = 0; i < size; ++i) {
		MappingSet *ms = tree->getMappingSetByIndex(i);
		if (!ms || ms->getNumOfMappings() == 0) continue;
		Mapping *mapping = ms->get(0);
		if (!mapping || !mapping->getMolecule()) continue;
		if (!seen.insert(mapping->getMolecule()->getComplexID()).second) continue;
		last = ms;
		cum += tree->getRateFactor(i);
		if (value < cum) return ms;
	}
	return last;
}


BasicRxnClass::BasicRxnClass(string name, double baseRate, string baseRateName, TransformationSet *transformationSet, System *s) :
	ReactionClass(name,baseRate,baseRateName,transformationSet,s)
{
	this->reactionType = BASIC_RXN;  //set as normal reaction here, but deriving reaction classes can change this
	reactantLists = new ReactantList *[n_reactants];
	//Set up the reactantLists
	for(unsigned int r=0; r<n_reactants; r++)
		reactantLists[r]=(new ReactantList(r,transformationSet,25,this->system));
	
	this->connectivityFlag = s->getConnectivityFlag();
	this->ruleMonkeyFastHomodimer = (n_reactants == 2
		&& !reactantMayFork[0] && !reactantMayFork[1]
		&& reactantTemplates[0] != 0 && reactantTemplates[1] != 0
		&& reactantTemplates[0]->hasIdenticalSingleMoleculePattern(reactantTemplates[1]));
}


BasicRxnClass::~BasicRxnClass()
{
    //cout<<"  -------------------------------\n  ----------------------------\n";
	//cout<<"Reaction: "<<name<<endl;
	//this->reactantLists[0]->printDetails();

	//this->reactantLists[0]->removeMappingSet(0);
	//this->reactantLists[0]->removeMappingSet(3);
	//this->reactantLists[0]->removeMappingSet(6);
	//this->reactantLists[0]->removeMappingSet(9);

	//cout<<endl<<endl<<endl;
	//this->reactantLists[0]->printDetails();




	if(DEBUG) cout<<"Destroying rxn: "<<name<<endl;

	for(unsigned int r=0; r<n_reactants; r++)
	{
		//delete reactantTemplates[r]; DO NOT DELETE HERE (MoleculeType has responsibility of
		//deleting all template molecules of its type now.
		delete reactantLists[r];
	}
	delete [] reactantLists;
}

void BasicRxnClass::init()
{
	for(unsigned int r=0; r<n_reactants; r++)
	{
		reactantTemplates[r]->getMoleculeType()->addReactionClass(this,r);
	}
}


void BasicRxnClass::prepareForSimulation()
{

}


/**
 * Updates a molecule's reaction membership and a reaction's reactant list
 *
 * If a molecule matches the TemplateMolecule of a reaction, then it gets added.
 * Note that NFsim has a single arbitrary TemplateMolecule for each reactant
 * complex for a reaction. So it assumes that you will always check the molecule
 * that matches the designated TemplateMolecule of a reaction for updates. So if
 * I modify the identification of reactant molecules in
 * TransformationSet::getListOfProducts(), I need to make sure that every molecule
 * that is part of a reaction whose propensity might change is included in the
 * listOfProducts.
 *
 * This is the gateway function to TemplateMolecule::compare().
 * @author Arvind Rasi Subramaniam
 * @param m - molecule that is being compared against the TemplateMolecule of a reaction
 * @param reactantPos - the reactant number among the reaction's reacant complexes
 * (note that every connected complex gets only one reactant number.)
 * @return true if there are no errors.
 */
bool BasicRxnClass::tryToAdd(Molecule *m, unsigned int reactantPos)
{
	if (system != 0 && system->isProfilingEnabled())
		system->recordProfileMatchCandidate();

	//First a bit of error checking, that you should skip unless we are debugging...
	//	if(reactantPos<0 || reactantPos>=n_reactants || m==NULL)
	//	{
	//		cout<<"Error adding molecule to reaction!!  Invalid molecule or reactant position given.  Quitting."<<endl;
	//		exit(1);
	//	}

	//Get the specified reactantList
	ReactantList *rl = reactantLists[reactantPos];

	//Check if the molecule is in this list
	int rxnIndex = m->getMoleculeType()->getRxnIndex(this,reactantPos);
	//cout<<" got mappingSetId: " << m->getRxnListMappingId(rxnIndex)<<" size: " <<rl->size()<<endl;
	//cout<< " testing whether to add molecule ";
	//m->printDetails();
	//cout<<" ... as a mormal reaction "<<this->name<<endl;


	//If this reaction has multiple instances, we always remove them all!
	// then we remap because other mappings may have changed.  Yes, this may
	// be more ineffecient, but it is the fast implementation
	if(rl->getHasClonedMappings()) {
		removeAllMatches(m,rxnIndex,rl);
	}

	// Cheap note for countDistinctComplexes(): while every matched molecule is a
	// singleton complex, no complex can hold two matches and the distinct-complex
	// count is just size().
	if (contextCountsPerComplex[reactantPos]) {
		rl->noteMappedComplexSize(m->getComplex()->getComplexSize());
	}

	//Try to map it, in every way the rule tells apart
	updateListMatches(m,reactantPos,rl,rxnIndex);

	return true;
}



void BasicRxnClass::remove(Molecule *m, unsigned int reactantPos)
{

	//First a bit of error checking...
	if(reactantPos<0 || reactantPos>=n_reactants || m==NULL)
	{
		cout<<"Error removing molecule from a reaction!!  Invalid molecule or reactant position given.  Quitting."<<endl;
		exit(1);
	}


	//Get the specified reactantList
	ReactantList *rl = reactantLists[reactantPos];

	//Take out every match the molecule holds: it can hold more than one
	int rxnIndex = m->getMoleculeType()->getRxnIndex(this,reactantPos);
	removeAllMatches(m,rxnIndex,rl);
}




void BasicRxnClass::notifyRateFactorChange(Molecule * m, int reactantIndex, int rxnListIndex)
{
	cerr<<"You are trying to notify a Basic Reaction of a rate Factor Change!!! You should only use this"<<endl;
	cerr<<"function for DORrxnClass rules!  For this offense, I must abort now."<<endl;
	exit(1);
}

namespace {

static const int kRuleMonkeyMaxNarySlots = 6;
static const int kRuleMonkeyMaxDistinctRetries = 64;

struct NaryPartitionRM {
	double mu;
	std::vector<unsigned int> blocks;
};

static int popcountMaskRM(unsigned int v) {
	int c = 0;
	for (; v != 0; v &= (v - 1)) ++c;
	return c;
}

static const std::vector<NaryPartitionRM>& getNaryPartitionsRM(int n) {
	static std::vector<NaryPartitionRM> cache[kRuleMonkeyMaxNarySlots + 1];
	if (!cache[n].empty()) return cache[n];

	std::vector<NaryPartitionRM> out;
	std::vector<int> blockOf(n, 0);
	std::function<void(int, int)> rec = [&](int idx, int nBlocks) {
		if (idx == n) {
			NaryPartitionRM p;
			p.blocks.assign(nBlocks, 0);
			for (int i = 0; i < n; ++i)
				p.blocks[blockOf[i]] |= (1u << i);
			p.mu = 1.0;
			for (size_t bi = 0; bi < p.blocks.size(); ++bi) {
				int sz = popcountMaskRM(p.blocks[bi]);
				double term = ((sz - 1) % 2 == 0) ? 1.0 : -1.0;
				for (int f = 2; f <= sz - 1; ++f) term *= f;
				p.mu *= term;
			}
			out.push_back(p);
			return;
		}
		for (int b = 0; b < nBlocks; ++b) {
			blockOf[idx] = b;
			rec(idx + 1, nBlocks);
		}
		blockOf[idx] = nBlocks;
		rec(idx + 1, nBlocks + 1);
	};
	rec(0, 0);
	cache[n] = out;
	return cache[n];
}

} // anonymous namespace

bool BasicRxnClass::isRuleMonkeySameComponents() const
{
	if (n_reactants != 2) return false;
	if (isPopulationType[0] || isPopulationType[1]) return false;
	if (contextCountsPerComplex[0] || contextCountsPerComplex[1]) return false;
	if (reactantTemplates[0]->getMoleculeType() != reactantTemplates[1]->getMoleculeType())
		return false;
	return transformationSet->hasSymBindingTransform()
	    || (transformationSet->usingSymmetryFactor()
	        && transformationSet->getSymmetryFactor() < 1.0);
}

double BasicRxnClass::ruleMonkeyCombinationCount() const
{
	if (n_reactants == 0) {
		return 1.0;
	}
	if (n_reactants == 1) {
		return (double)getCorrectedReactantCount(0);
	}
	if (n_reactants == 2) {
		// Match RuleMonkey 3.x (compute_propensity):
		//   - For same_components homodimers (A + A on the same component),
		//     analytically deflate self-molecule pairs: (N0 * N1 - sum_m c0(m)*c1(m)).
		//     (baseRate already carries the 0.5 symmetry factor.)
		//   - For all other bimolecular rules, use the product of reactant counts;
		//     same-molecule and same-complex pairs (under -cb/-bscb) are rejected
		//     at fire time as null events by TransformationSet::checkMolecularity().
		if (isRuleMonkeySameComponents()) {
			int size0 = reactantLists[0]->size();
			int size1 = reactantLists[1]->size();
			if (size0 == 0 || size1 == 0) return 0.0;

			// Fast O(1) path: only valid when both reactant templates are identical
			// single-molecule patterns with no symmetric or disjoint components,
			// guaranteeing each molecule has at most one mapping and both lists
			// contain the exact same set of molecules.
			if (ruleMonkeyFastHomodimer
			    && !reactantLists[0]->getHasClonedMappings()
			    && !reactantLists[1]->getHasClonedMappings()
			    && size0 == size1) {
				double n = (double)size0;
				return n * (n - 1.0);
			}

			// Multi-site homodimer (e.g., A(b,b) + A(b,b)): O(N) sum_m c0(m)*c1(m).
			static thread_local std::unordered_map<Molecule*, std::pair<int, int> > molCounts;
			molCounts.clear();
			for (int i = 0; i < size0; ++i) {
				MappingSet *ms = reactantLists[0]->getMappingSetByIndex(i);
				if (ms && ms->getNumOfMappings() > 0 && ms->get(0) && ms->get(0)->getMolecule()) {
					molCounts[ms->get(0)->getMolecule()].first++;
				}
			}
			for (int j = 0; j < size1; ++j) {
				MappingSet *ms = reactantLists[1]->getMappingSetByIndex(j);
				if (ms && ms->getNumOfMappings() > 0 && ms->get(0) && ms->get(0)->getMolecule()) {
					molCounts[ms->get(0)->getMolecule()].second++;
				}
			}
			double sameMolPairs = 0.0;
			for (auto it = molCounts.begin(); it != molCounts.end(); ++it) {
				sameMolPairs += (double)it->second.first * (double)it->second.second;
			}
			double valid = (double)size0 * (double)size1 - sameMolPairs;
			return (valid > 0.0) ? valid : 0.0;
		}
		return (double)getCorrectedReactantCount(0) * (double)getCorrectedReactantCount(1);
	}

	// N-ary (3 <= n_reactants <= 6) without population types:
	// Match RuleMonkey 3.x nary_distinct_sum using Mobius inversion on the
	// partition lattice over distinct seed molecules.
	bool hasPop = false;
	for (unsigned int i = 0; i < n_reactants; ++i) {
		if (isPopulationType[i]) { hasPop = true; break; }
	}
	if (!hasPop && (int)n_reactants <= kRuleMonkeyMaxNarySlots) {
		const int n = (int)n_reactants;
		static thread_local std::unordered_map<Molecule*, std::array<int, kRuleMonkeyMaxNarySlots> > slotCounts;
		static thread_local std::vector<MappingSet*> reps;
		slotCounts.clear();

		for (int s = 0; s < n; ++s) {
			collectReactantRepresentatives(reactantLists[s], contextCountsPerComplex[s], reps);
			if (reps.empty()) return 0.0;
			for (size_t i = 0; i < reps.size(); ++i) {
				MappingSet *ms = reps[i];
				if (ms && ms->getNumOfMappings() > 0 && ms->get(0) && ms->get(0)->getMolecule()) {
					Molecule *m = ms->get(0)->getMolecule();
					auto it = slotCounts.find(m);
					if (it == slotCounts.end()) {
						std::array<int, kRuleMonkeyMaxNarySlots> arr;
						arr.fill(0);
						arr[s] = 1;
						slotCounts.emplace(m, arr);
					} else {
						it->second[s]++;
					}
				}
			}
		}

		const unsigned int maskCount = (1u << n);
		double subsetTotals[1u << kRuleMonkeyMaxNarySlots];
		for (unsigned int mask = 0; mask < maskCount; ++mask) subsetTotals[mask] = 0.0;

		for (auto it = slotCounts.begin(); it != slotCounts.end(); ++it) {
			const auto &arr = it->second;
			for (unsigned int mask = 1; mask < maskCount; ++mask) {
				double prod = 1.0;
				for (int s = 0; s < n; ++s) {
					if (mask & (1u << s)) {
						if (arr[s] == 0) { prod = 0.0; break; }
						prod *= (double)arr[s];
					}
				}
				subsetTotals[mask] += prod;
			}
		}

		const std::vector<NaryPartitionRM>& partitions = getNaryPartitionsRM(n);
		double distinctTuples = 0.0;
		for (size_t pi = 0; pi < partitions.size(); ++pi) {
			double term = partitions[pi].mu;
			for (size_t bi = 0; bi < partitions[pi].blocks.size(); ++bi) {
				term *= subsetTotals[partitions[pi].blocks[bi]];
			}
			distinctTuples += term;
		}
		return (distinctTuples > 0.0) ? distinctTuples : 0.0;
	}

	double validCombinations = 1.0;
	for(unsigned int i=0; i<n_reactants; i++) {
		validCombinations *= (double)getCorrectedReactantCount(i);
	}
	return validCombinations;
}

double BasicRxnClass::exactRuleMonkey_a()
{
	if(this->totalRateFlag) {
		double exact_a = baseRate;
		if (exact_a > 0.0 && !hasValidTotalRateMatch()) {
			exact_a = 0.0;
		}
		return exact_a;
	}

	return ruleMonkeyCombinationCount() * baseRate;
}

bool BasicRxnClass::hasValidTotalRateMatch() const
{
	if (n_reactants == 0) return true;
	if (n_reactants >= 2) {
		return hasValidMultiReactantTuple(
			transformationSet, reactantLists, n_reactants,
			isPopulationType, identicalPopCountCorrection);
	}
	return getCorrectedReactantCount(0) > 0;
}

double BasicRxnClass::update_a()
{
	if (useRuleMonkey) {
		a = exactRuleMonkey_a();
		return a;
	}
	// Use the total rate law convention (macroscopic rate)
	if(this->totalRateFlag) {
		a=baseRate;
		if (a > 0.0 && !hasValidTotalRateMatch()) {
			a = 0.0;
		}

	// Use the standard microscopic rate
	} else {
		a = 1.0;
		for(unsigned int i=0; i<n_reactants; i++) {
			a*=getCorrectedReactantCount(i);
		}
		a*=baseRate;
	}
	return a;
}


int BasicRxnClass::getReactantCount(unsigned int reactantIndex) const
{
	return isPopulationType[reactantIndex] ?
			   reactantLists[reactantIndex]->getPopulation()
			 : reactantLists[reactantIndex]->size();
}


int BasicRxnClass::getCorrectedReactantCount(unsigned int reactantIndex) const
{
	if (this->totalRateFlag && transformationSet != nullptr) {
		const bool checkReactant = transformationSet->hasReactantFilters();
		const bool checkSingleMol = (n_reactants == 1 &&
			transformationSet->getComplexBookkeeping() &&
			(transformationSet->getProductsCannotForm() ||
			 transformationSet->hasProductSideChecks()));
		if (checkReactant || checkSingleMol) {
			ReactantList *rl = reactantLists[reactantIndex];
			const int sz = rl->size();
			int validCount = 0;
			for (int i = 0; i < sz; ++i) {
				MappingSet *ms = rl->getMappingSetByIndex(static_cast<unsigned int>(i));
				if (ms == nullptr || ms->getNumOfMappings() == 0) continue;
				Mapping *m0 = ms->get(0);
				if (m0 == nullptr || m0->getMolecule() == nullptr) continue;
				Molecule *mol = m0->getMolecule();
				if (checkReactant && !transformationSet->checkReactantFilters(static_cast<int>(reactantIndex), mol)) continue;
				if (checkSingleMol) {
					MappingSet *single[1] = { ms };
					if (!transformationSet->checkMolecularity(single)) continue;
				}
				validCount += isPopulationType[reactantIndex] ? mol->getPopulation() : 1;
			}
			if (isPopulationType[reactantIndex]) {
				return std::max(validCount - identicalPopCountCorrection[reactantIndex], 0);
			}
			return validCount;
		}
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

void BasicRxnClass::printFullDetails() const
{
	cout<<"BasicRxnClass: "<<name<<endl;
	for(unsigned int i=0; i<n_reactants; i++)
		reactantLists[i]->printDetails();
}


void BasicRxnClass::pickValidTotalRateMappingSets() const
{
	NfsimRNG &rng = system->getRNG();
	const bool checkReactant = transformationSet->hasReactantFilters();
	const bool checkSingleMol = (n_reactants == 1 &&
		transformationSet->getComplexBookkeeping() &&
		(transformationSet->getProductsCannotForm() ||
		 transformationSet->hasProductSideChecks()));
	constexpr int kMaxRejectionAttempts = 64;

	// Fast O(1) rejection sampling for multi-reactant rules without reactant filters.
	if (n_reactants >= 2 && !checkReactant) {
		for (unsigned int i = 0; i < n_reactants; ++i) {
			if (reactantLists[i] == nullptr || reactantLists[i]->size() <= 0) {
				for (unsigned int j = 0; j < n_reactants; ++j) mappingSet[j] = nullptr;
				return;
			}
		}
		for (int attempt = 0; attempt < kMaxRejectionAttempts; ++attempt) {
			for (unsigned int i = 0; i < n_reactants; ++i) {
				if (isPopulationType[i]) {
					reactantLists[i]->pickRandomFromPopulation(mappingSet[i], rng);
				} else {
					reactantLists[i]->pickRandom(mappingSet[i], rng);
				}
			}
			if (transformationSet->checkMolecularity(mappingSet)) {
				return;
			}
		}
	}

	vector<vector<MappingSet *> > validPerSlot(n_reactants);
	vector<int> totalPopPerSlot(n_reactants, 0);
	for (unsigned int i = 0; i < n_reactants; ++i) {
		ReactantList *rl = reactantLists[i];
		const int sz = rl->size();
		auto &valid = validPerSlot[i];
		int totalPop = 0;
		for (int k = 0; k < sz; ++k) {
			MappingSet *ms = rl->getMappingSetByIndex(static_cast<unsigned int>(k));
			if (ms == nullptr || ms->getNumOfMappings() == 0) continue;
			Mapping *m0 = ms->get(0);
			if (m0 == nullptr || m0->getMolecule() == nullptr) continue;
			Molecule *mol = m0->getMolecule();
			if (checkReactant && !transformationSet->checkReactantFilters(static_cast<int>(i), mol)) continue;
			if (checkSingleMol) {
				MappingSet *single[1] = { ms };
				if (!transformationSet->checkMolecularity(single)) continue;
			}
			valid.push_back(ms);
			if (isPopulationType[i]) totalPop += mol->getPopulation();
		}
		totalPopPerSlot[i] = totalPop;
	}

	auto sampleSlot = [&](unsigned int i) -> MappingSet * {
		const auto &valid = validPerSlot[i];
		if (valid.empty()) return nullptr;
		if (isPopulationType[i] && totalPopPerSlot[i] > 0) {
			int target = rng.random_int(0, totalPopPerSlot[i]);
			int acc = 0;
			MappingSet *chosen = valid.back();
			for (MappingSet *cand : valid) {
				acc += cand->get(0)->getMolecule()->getPopulation();
				if (target < acc) {
					chosen = cand;
					break;
				}
			}
			return chosen;
		}
		return valid[static_cast<size_t>(rng.random_int(0, static_cast<int>(valid.size())))];
	};

	if (n_reactants == 1) {
		mappingSet[0] = sampleSlot(0);
		return;
	}

	for (unsigned int i = 0; i < n_reactants; ++i) {
		if (validPerSlot[i].empty()) {
			for (unsigned int j = 0; j < n_reactants; ++j) mappingSet[j] = nullptr;
			return;
		}
	}

	for (int attempt = 0; attempt < kMaxRejectionAttempts; ++attempt) {
		for (unsigned int i = 0; i < n_reactants; ++i) {
			mappingSet[i] = sampleSlot(i);
		}
		if (transformationSet->checkMolecularity(mappingSet)) {
			return;
		}
	}

	// Exact fallback when random draws did not hit a valid combination:
	// reservoir-sample uniformly across all valid tuples.
	vector<MappingSet *> tuple(n_reactants, nullptr);
	vector<MappingSet *> chosen(n_reactants, nullptr);
	int validCount = 0;
	std::function<void(unsigned int)> enumerate = [&](unsigned int r) {
		if (r == n_reactants) {
			if (transformationSet->checkMolecularity(tuple.data())) {
				++validCount;
				if (rng.random_int(0, validCount) == 0) {
					chosen = tuple;
				}
			}
			return;
		}
		for (MappingSet *ms : validPerSlot[r]) {
			tuple[r] = ms;
			enumerate(r + 1);
		}
	};
	enumerate(0);
	for (unsigned int i = 0; i < n_reactants; ++i) {
		mappingSet[i] = (validCount > 0) ? chosen[i] : nullptr;
	}
}


void BasicRxnClass::pickRuleMonkeyMappingSets(double random_A_number) const
{
	if (this->totalRateFlag && transformationSet != nullptr && n_reactants > 0) {
		pickValidTotalRateMappingSets();
		return;
	}
	auto pickSlot = [&](unsigned int i) {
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
	};

	if (!totalRateFlag && n_reactants == 2 && isRuleMonkeySameComponents()) {
		// Match RuleMonkey 3.x select_reactants (same_components path):
		// propensity deflated same-molecule pairs analytically, so retry until
		// two distinct seed molecules are drawn (up to kRuleMonkeyMaxDistinctRetries).
		for (int retry = 0; retry < kRuleMonkeyMaxDistinctRetries; ++retry) {
			pickSlot(0);
			pickSlot(1);
			Molecule *m0 = (mappingSet[0] && mappingSet[0]->getNumOfMappings() > 0 && mappingSet[0]->get(0))
			                   ? mappingSet[0]->get(0)->getMolecule() : 0;
			Molecule *m1 = (mappingSet[1] && mappingSet[1]->getNumOfMappings() > 0 && mappingSet[1]->get(0))
			                   ? mappingSet[1]->get(0)->getMolecule() : 0;
			if (m0 != 0 && m1 != 0 && m0 != m1) return;
		}
		return;
	}

	if (!totalRateFlag && n_reactants >= 3 && (int)n_reactants <= kRuleMonkeyMaxNarySlots) {
		bool hasPop = false;
		for (unsigned int i = 0; i < n_reactants; ++i) {
			if (isPopulationType[i]) { hasPop = true; break; }
		}
		if (!hasPop) {
			for (int retry = 0; retry < kRuleMonkeyMaxDistinctRetries; ++retry) {
				bool allDistinct = true;
				for (unsigned int i = 0; i < n_reactants; ++i) {
					pickSlot(i);
					Molecule *mi = (mappingSet[i] && mappingSet[i]->getNumOfMappings() > 0 && mappingSet[i]->get(0))
					                   ? mappingSet[i]->get(0)->getMolecule() : 0;
					if (mi == 0) { allDistinct = false; break; }
					for (unsigned int j = 0; j < i; ++j) {
						Molecule *mj = mappingSet[j]->get(0)->getMolecule();
						if (mi == mj) { allDistinct = false; break; }
					}
					if (!allDistinct) break;
				}
				if (allDistinct) return;
			}
			return;
		}
	}

	for (unsigned int i = 0; i < n_reactants; ++i) {
		pickSlot(i);
	}
}


void BasicRxnClass::pickMappingSets(double random_A_number) const
{
	if (useRuleMonkey) {
		pickRuleMonkeyMappingSets(random_A_number);
		return;
	}
	if (this->totalRateFlag && transformationSet != nullptr && n_reactants > 0) {
		pickValidTotalRateMappingSets();
		return;
	}
	//Note here that we completely ignore the argument.  The argument is only
	//used for DOR reactions because we need that number to select the reactant to fire

	//Select a reactant from each list
	for(unsigned int i=0; i<n_reactants; i++)
	{
		if ( isPopulationType[i] ) {
			reactantLists[i]->pickRandomFromPopulation(mappingSet[i], system->getRNG());
		} else if (contextCountsPerComplex[i]) {
			// bngsim: once per complex, as getCorrectedReactantCount() counts it
			pickOncePerComplex(reactantLists[i], mappingSet[i], system);
		} else {
			reactantLists[i]->pickRandom(mappingSet[i], system->getRNG());
		}
	}
}
