
#include "transformation.hh"
#include "../../NFcore/compartment.hh"
#include "../../NFcore/NFcore.hh"

using namespace std;
using namespace NFcore;

static void invalidateMovedComplex(Molecule *molecule)
{
	// Complex tracking is optional. getComplex() indexes the complex table and
	// must not be called for molecules created while bookkeeping is disabled.
	if (molecule->getComplexID() >= 0)
		molecule->getComplex()->unsetCanonical();
}

EmptyTransform::EmptyTransform() :
		Transformation(TransformationFactory::EMPTY)
{
	this->cIndex=-1;
	this->tm = NULL;
}
EmptyTransform::EmptyTransform(int cIndex) :
		Transformation(TransformationFactory::EMPTY)
{
	this->cIndex=cIndex;
	this->tm = NULL;
}
EmptyTransform::EmptyTransform(int cIndex, TemplateMolecule * tm) :
		Transformation(TransformationFactory::EMPTY)
{
	this->cIndex=cIndex;
	this->tm = tm;
}

///////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////
StateChangeTransform::StateChangeTransform(int cIndex, int newValue) :
	Transformation(TransformationFactory::STATE_CHANGE)
{
	this->cIndex = cIndex;
	this->newValue = newValue;
	this->tm = NULL;
}
StateChangeTransform::StateChangeTransform(int cIndex, int newValue, TemplateMolecule * tm) :
	Transformation(TransformationFactory::STATE_CHANGE)
{
	this->cIndex = cIndex;
	this->newValue = newValue;
	this->tm = tm;
}
void StateChangeTransform::apply(Mapping *m, MappingSet **ms)
{
	m->getMolecule()->setComponentState(cIndex,newValue);
}
// AS2023 - alternative call sig to store a log of the transform
void StateChangeTransform::apply(Mapping *m, MappingSet **ms, string &logstr)
{
	m->getMolecule()->setComponentState(cIndex,newValue);
	if (!logstr.empty()) {
		logstr += string("          [\"StateChange\",") 
			   + to_string(m->getMolecule()->getUniqueID()) 
			   + "," + to_string(cIndex) + "," 
			   + to_string(newValue) + "],\n";
	}
}



///////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////
IncrementStateTransform::IncrementStateTransform(unsigned int cIndex) :
	Transformation(TransformationFactory::INCREMENT_STATE)
{
	this->cIndex = cIndex;
	this->tm = NULL;
}
IncrementStateTransform::IncrementStateTransform(unsigned int cIndex, TemplateMolecule * tm) :
	Transformation(TransformationFactory::INCREMENT_STATE)
{
	this->cIndex = cIndex;
	this->tm = tm;
}
void IncrementStateTransform::apply(Mapping *m, MappingSet **ms)
{
	int oldValue = m->getMolecule()->getComponentState(cIndex);
	m->getMolecule()->setComponentState(cIndex,oldValue+1);
}
// AS2023 - alternative call sig to store a log of the transform
void IncrementStateTransform::apply(Mapping *m, MappingSet **ms, string &logstr)
{
	int oldValue = m->getMolecule()->getComponentState(cIndex);
	m->getMolecule()->setComponentState(cIndex,oldValue+1);
	if (!logstr.empty()) {
		logstr += "          [\"IncrementState\","
		       + to_string(m->getMolecule()->getUniqueID()) 
			   + "," + to_string(cIndex) 
			   + "," + to_string(oldValue+1) 
			   + "],\n";
	}
}


///////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////
DecrementStateTransform::DecrementStateTransform(unsigned int cIndex) :
	Transformation(TransformationFactory::DECREMENT_STATE)
{
	this->cIndex = cIndex;
	this->tm = NULL;
}
DecrementStateTransform::DecrementStateTransform(unsigned int cIndex, TemplateMolecule * tm) :
	Transformation(TransformationFactory::DECREMENT_STATE)
{
	this->cIndex = cIndex;
	this->tm = tm;
}
void DecrementStateTransform::apply(Mapping *m, MappingSet **ms)
{
	int oldValue = m->getMolecule()->getComponentState(cIndex);
	m->getMolecule()->setComponentState(cIndex,oldValue-1);
}
// AS2023 - alternative call sig to store a log of the transform
void DecrementStateTransform::apply(Mapping *m, MappingSet **ms, string &logstr)
{
	int oldValue = m->getMolecule()->getComponentState(cIndex);
	m->getMolecule()->setComponentState(cIndex,oldValue-1);
	if (!logstr.empty()) {
		logstr += "          [\"DecrementState\","
		       + to_string(m->getMolecule()->getUniqueID())
			   + "," + to_string(cIndex) 
			   + "," + to_string(oldValue-1)
			   + "],\n";
	}
}




///////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////

NewMoleculeBindingTransform::NewMoleculeBindingTransform(int cIndex, int otherReactantIndex, int otherMappingIndex) :
		BindingTransform(cIndex, otherReactantIndex, otherMappingIndex)
{ }

NewMoleculeBindingTransform::NewMoleculeBindingTransform(int cIndex, int otherReactantIndex, int otherMappingIndex, TemplateMolecule * tm) :
		BindingTransform(cIndex, otherReactantIndex, otherMappingIndex, tm)
{ }

bool NewMoleculeBindingTransform::checkForNullCondition(Mapping *m, MappingSet **ms)
{
	// binding to a new molecule cannot break a null condition (because null conditions are thus far
	// dependent on molecularity, which must be correct if the molecule did not exist in the reactant pattern.
	return false;
}


///////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////
BindingTransform::BindingTransform(int cIndex, int otherReactantIndex, int otherMappingIndex) :
	Transformation(TransformationFactory::BINDING)
{
	this->cIndex=cIndex;
	this->otherReactantIndex=otherReactantIndex;
	this->otherMappingIndex=otherMappingIndex;
	this->tm = NULL;
}
BindingTransform::BindingTransform(int cIndex, int otherReactantIndex, int otherMappingIndex, TemplateMolecule * tm) :
	Transformation(TransformationFactory::BINDING)
{
	this->cIndex=cIndex;
	this->otherReactantIndex=otherReactantIndex;
	this->otherMappingIndex=otherMappingIndex;
	this->tm = tm;
}

void BindingTransform::apply(Mapping *m, MappingSet **ms)
{
	Mapping *m2 = ms[this->otherReactantIndex]->get(this->otherMappingIndex);

	// PRE-CHECK: Verify both sites are still unbound. The bond state can change
	// between when the reaction was selected and when it is applied.
	if(m->getMolecule()->isBindingSiteBonded(m->getIndex()) || 
	   m2->getMolecule()->isBindingSiteBonded(m2->getIndex())) {
		// Sites became occupied since reaction was selected - treat as null event
		System::NULL_EVENT_COUNTER++;
		return;
	}

	Molecule::bind(m->getMolecule(),m->getIndex(), m2->getMolecule(), m2->getIndex());
}
// AS2023 - alternative call sig to store a log of the transform
void BindingTransform::apply(Mapping *m, MappingSet **ms, string &logstr)
{
	//cout<<" cIndex: "<<cIndex;
	//cout<<" otherReactantIndex: "<<otherReactantIndex;
	//cout<<" otherMappingIndex: "<<otherMappingIndex;

	Mapping *m2 = ms[this->otherReactantIndex]->get(this->otherMappingIndex);

	//Currently, this is set to block all binding events that happen internally to a single
	//molecule.  I think this is reasonable to do...
	// (Intra-molecular binding is probably ok. BNGL supports it. --Justin.)
	// (this is commented out, and so nfsim now supports internal binding events --michael)
	//
	//if(m->getMolecule()->getUniqueID()==m2->getMolecule()->getUniqueID()) { // && m->getIndex() == m2->getIndex()) {
	//	System::NULL_EVENT_COUNTER++;
	//} else {

	// PRE-CHECK: Verify both sites are still unbound. The bond state can change
	// between when the reaction was selected and when it is applied.
	if(m->getMolecule()->isBindingSiteBonded(m->getIndex()) || 
	   m2->getMolecule()->isBindingSiteBonded(m2->getIndex())) {
		// Sites became occupied since reaction was selected - treat as null event
		System::NULL_EVENT_COUNTER++;
		return;
	}

	Molecule::bind(m->getMolecule(),m->getIndex(), m2->getMolecule(), m2->getIndex());
	if (!logstr.empty()) {
		logstr += "          [\"AddBond\","
		       + to_string(m->getMolecule()->getUniqueID())
			   + "," +  to_string(m->getIndex())
			   + "," + to_string(m2->getMolecule()->getUniqueID())
			   + "," +  to_string(m2->getIndex())  + "],\n";
	}
}

bool BindingTransform::checkForNullCondition(Mapping *m, MappingSet **ms)
{
	// the null condition in this case is if a molecule is trying to bind a site to the same site on itself!
	Mapping *m2 = ms[this->otherReactantIndex]->get(this->otherMappingIndex);
	if(m->getMolecule()->getUniqueID()==m2->getMolecule()->getUniqueID() && m->getIndex() == m2->getIndex())
	{
		System::NULL_EVENT_COUNTER++;
		return true;
	}
	return false;
}

///////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////
UnbindingTransform::UnbindingTransform(int cIndex) :
	Transformation(TransformationFactory::UNBINDING)
{
	this->cIndex=cIndex;
	this->tm = NULL;
	this->separatesProducts = false;
	this->keepsProductsConnected = false;
}
UnbindingTransform::UnbindingTransform(int cIndex, TemplateMolecule * tm) :
	Transformation(TransformationFactory::UNBINDING)
{
	this->cIndex=cIndex;
	this->tm = tm;
	this->separatesProducts = false;
	this->keepsProductsConnected = false;
}
void UnbindingTransform::apply(Mapping *m, MappingSet **ms)
{   
	vector<int> tpl = Molecule::unbind(m->getMolecule(),m->getIndex());
	int m2id = tpl[0];
	int c2id = tpl[1];
}
// AS2023 - alternative call sig to store a log of the transform
void UnbindingTransform::apply(Mapping *m, MappingSet **ms, string &logstr)
{   //cout<<"unbinding.."<<endl;
	vector<int> tpl = Molecule::unbind(m->getMolecule(),m->getIndex());
	int m2id = tpl[0];
	int c2id = tpl[1];
	if (!logstr.empty()) {
		logstr += "          [\"DeleteBond\","
		       + to_string(m->getMolecule()->getUniqueID())
			   + "," + to_string(m->getIndex()) 
			   + "," + to_string(m2id) 
			   + "," + to_string(c2id) 
			   + "],\n";
	}

}

///////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////
AddSpeciesTransform::AddSpeciesTransform(SpeciesCreator *sc) :
	Transformation(TransformationFactory::ADD)
{
	this->sc=sc;
	this->tm = NULL;
}

AddSpeciesTransform::AddSpeciesTransform(SpeciesCreator *sc, TemplateMolecule * tm) :
	Transformation(TransformationFactory::ADD)
{
	this->sc=sc;
	this->tm = tm;
}

AddSpeciesTransform::~AddSpeciesTransform()
{
	delete sc;
}

void AddSpeciesTransform::apply(Mapping *m, MappingSet **ms)
{
	this->sc->create();
}
// AS2023 - alternative call sig to store a log of the transform
void AddSpeciesTransform::apply(Mapping *m, MappingSet **ms, string &logstr)
{
	this->sc->create(logstr);
}


///////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////
AddMoleculeTransform::AddMoleculeTransform( MoleculeCreator * _mc )
 : Transformation( TransformationFactory::ADD )
{
	this->mc = _mc;
	new_molecule = NULL;
	this->tm = NULL;
}

AddMoleculeTransform::AddMoleculeTransform( MoleculeCreator * _mc, TemplateMolecule * tm)
 : Transformation( TransformationFactory::ADD )
{
	this->mc = _mc;
	new_molecule = NULL;
	this->tm = tm;
}


AddMoleculeTransform::~AddMoleculeTransform()
{
	delete mc;
}


bool
AddMoleculeTransform::isPopulationType() const
{
	return mc->isPopulationType();
};


// get pointer to population molecule
Molecule *
AddMoleculeTransform::get_population_pointer() const
{
	return mc->get_population_pointer();
};

void AddMoleculeTransform::apply_and_map(MappingSet *ms, Compartment *inheritedCompartment)
{
	// create molecule and get pointer
	new_molecule = this->mc->create_molecule(inheritedCompartment);

	// point mappings to the new molecule
	unsigned int n_mappings = ms->getNumOfMappings();
	for ( unsigned int im = 0;  im < n_mappings;  ++im )
	{
		ms->set( im, new_molecule );
	}
}
// AS2023 - alternative call sig to store a log of the transform
void AddMoleculeTransform::apply_and_map(MappingSet *ms, string &logstr,
		Compartment *inheritedCompartment)
{
	// create molecule and get pointer
	new_molecule = this->mc->create_molecule(logstr, inheritedCompartment);

	// point mappings to the new molecule
	unsigned int n_mappings = ms->getNumOfMappings();
	for ( unsigned int im = 0;  im < n_mappings;  ++im )
	{
		ms->set( im, new_molecule );
	}
}



///////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////
RemoveMoleculeTransform::RemoveMoleculeTransform(int removalType) :
	Transformation(TransformationFactory::REMOVE) {
	this->removalType=removalType;
	this->tm = NULL;
}

RemoveMoleculeTransform::RemoveMoleculeTransform(int removalType, TemplateMolecule * tm) :
	Transformation(TransformationFactory::REMOVE) {
	this->removalType=removalType;
	this->tm = tm;
}

void RemoveMoleculeTransform::apply(Mapping *m, MappingSet **ms)
{
	cout << "!! Warning: calling apply from a RemoveMoleculeTransform!"
	     << "!! This cannot be handled here! The TransformationSet object should handle this!" << endl;
}
// AS2023 - alternative call sig to store a log of the transform
void RemoveMoleculeTransform::apply(Mapping *m, MappingSet **ms, string &logstr)
{
	cout << "!! Warning: calling apply from a RemoveMoleculeTransform!"
	     << "!! This cannot be handled here! The TransformationSet object should handle this!" << endl;
}


///////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////
DecrementPopulationTransform::DecrementPopulationTransform() :
	Transformation(TransformationFactory::DECREMENT_POPULATION)
{
	this->cIndex = -1;
	this->tm = NULL;
}
DecrementPopulationTransform::DecrementPopulationTransform(TemplateMolecule * tm) :
	Transformation(TransformationFactory::DECREMENT_POPULATION)
{
	this->cIndex = -1;
	this->tm = tm;
}
void DecrementPopulationTransform::apply(Mapping *m, MappingSet **ms)
{
	m->getMolecule()->decrementPopulation();
}
// AS2023 - alternative call sig to store a log of the transform
void DecrementPopulationTransform::apply(Mapping *m, MappingSet **ms, string &logstr)
{
	m->getMolecule()->decrementPopulation();
	if (!logstr.empty()) {
		logstr += "          [\"DecrementPopulation\","
		       + to_string(m->getMolecule()->getUniqueID()) + "],\n";
	}
}


/////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////
LocalFunctionReference::LocalFunctionReference(string PointerName, int scope, TemplateMolecule *tm)
	: Transformation(TransformationFactory::LOCAL_FUNCTION_REFERENCE) {

	this->PointerName=PointerName;
	this->scope=scope;
	this->tm=tm;

}




///////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////
NFcore::Transformation * TransformationFactory::genEmptyTransform()
{
	return new EmptyTransform();
}
NFcore::Transformation * TransformationFactory::genStateChangeTransform(unsigned int stateIndex, int newStateValue)
{
	return new StateChangeTransform(stateIndex, newStateValue);
}
NFcore::Transformation * TransformationFactory::genBindingTransform1(unsigned int bSiteIndex, unsigned int otherReactantIndex, unsigned int otherMappingIndex)
{
	return new BindingTransform(bSiteIndex, otherReactantIndex, otherMappingIndex);
}
NFcore::Transformation * TransformationFactory::genNewMoleculeBindingTransform1(unsigned int bSiteIndex, unsigned int otherReactantIndex, unsigned int otherMappingIndex)
{
	return new NewMoleculeBindingTransform(bSiteIndex, otherReactantIndex, otherMappingIndex);
}
NFcore::Transformation * TransformationFactory::genBindingTransform2(unsigned int bSiteIndex)
{
	return new EmptyTransform(bSiteIndex);
}
NFcore::Transformation * TransformationFactory::genUnbindingTransform(unsigned int bSiteIndex)
{
	return new UnbindingTransform(bSiteIndex);
}
NFcore::AddSpeciesTransform * TransformationFactory::genAddSpeciesTransform(SpeciesCreator *sc)
{
	return new AddSpeciesTransform(sc);
}
NFcore::AddMoleculeTransform * TransformationFactory::genAddMoleculeTransform(MoleculeCreator *mc)
{
	return new AddMoleculeTransform(mc);
}
NFcore::Transformation * TransformationFactory::genRemoveMoleculeTransform(int removalType)
{
	return new RemoveMoleculeTransform(removalType);
}


NFcore::Transformation * TransformationFactory::genIncrementStateTransform(unsigned int cIndex)
{
	return new IncrementStateTransform(cIndex);
}
NFcore::Transformation * TransformationFactory::genDecrementStateTransform(unsigned int cIndex)
{
	return new DecrementStateTransform(cIndex);
}

NFcore::Transformation * TransformationFactory::genDecrementPopulationTransform()
{
	return new DecrementPopulationTransform();
}


Transformation * TransformationFactory::genLocalFunctionReference(string PointerName, int type, TemplateMolecule *tm)
{
	return new LocalFunctionReference(PointerName, type, tm);
}



NFcore::Transformation * TransformationFactory::genStateChangeTransform(unsigned int stateIndex, int newStateValue, TemplateMolecule * tm)
{
	return new StateChangeTransform(stateIndex, newStateValue, tm);
}
NFcore::Transformation * TransformationFactory::genBindingTransform1(unsigned int bSiteIndex, unsigned int otherReactantIndex, unsigned int otherMappingIndex, TemplateMolecule * tm)
{
	return new BindingTransform(bSiteIndex, otherReactantIndex, otherMappingIndex, tm);
}
NFcore::Transformation * TransformationFactory::genNewMoleculeBindingTransform1(unsigned int bSiteIndex, unsigned int otherReactantIndex, unsigned int otherMappingIndex, TemplateMolecule * tm)
{
	return new NewMoleculeBindingTransform(bSiteIndex, otherReactantIndex, otherMappingIndex, tm);
}
NFcore::Transformation * TransformationFactory::genBindingTransform2(unsigned int bSiteIndex, TemplateMolecule * tm)
{
	return new EmptyTransform(bSiteIndex, tm);
}
NFcore::Transformation * TransformationFactory::genUnbindingTransform(unsigned int bSiteIndex, TemplateMolecule * tm)
{
	return new UnbindingTransform(bSiteIndex, tm);
}
NFcore::Transformation * TransformationFactory::genUnbindingTransform2(unsigned int bSiteIndex, TemplateMolecule * tm)
{
	return new EmptyTransform(bSiteIndex, tm);
}
NFcore::AddSpeciesTransform * TransformationFactory::genAddSpeciesTransform(SpeciesCreator *sc, TemplateMolecule * tm)
{
	return new AddSpeciesTransform(sc, tm);
}
NFcore::AddMoleculeTransform * TransformationFactory::genAddMoleculeTransform(MoleculeCreator *mc, TemplateMolecule * tm)
{
	return new AddMoleculeTransform(mc, tm);
}
NFcore::Transformation * TransformationFactory::genRemoveMoleculeTransform(int removalType, TemplateMolecule * tm)
{
	return new RemoveMoleculeTransform(removalType, tm);
}


NFcore::Transformation * TransformationFactory::genIncrementStateTransform(unsigned int cIndex, TemplateMolecule * tm)
{
	return new IncrementStateTransform(cIndex, tm);
}
NFcore::Transformation * TransformationFactory::genDecrementStateTransform(unsigned int cIndex, TemplateMolecule * tm)
{
	return new DecrementStateTransform(cIndex, tm);
}

NFcore::Transformation * TransformationFactory::genDecrementPopulationTransform(TemplateMolecule * tm)
{
	return new DecrementPopulationTransform(tm);
}










///////////////////////////////////////////////////////////////
///////////////////////////////////////////////////////////////
MoveTransformation::MoveTransformation(Compartment * newCompartment, bool moveConnected) :
	Transformation(TransformationFactory::MOVE)
{
	this->newCompartment = newCompartment;
	this->sourceCompartment = NULL;
	this->moveConnected = moveConnected;
	this->isSpeciesTransport = false;
	this->flipOrientation = false;
	this->system = NULL;
	this->tm = NULL;
	this->reactantIndex = -1;
}

MoveTransformation::MoveTransformation(Compartment * newCompartment, TemplateMolecule * tm, bool moveConnected,
		int reactantIndex, const vector<int> &excludedMappingIndices,
		bool isSpeciesTransport, Compartment * sourceCompartment,
		bool flipOrientation, System * system) :
	Transformation(TransformationFactory::MOVE)
{
	this->newCompartment = newCompartment;
	this->sourceCompartment = sourceCompartment;
	this->moveConnected = moveConnected;
	this->isSpeciesTransport = isSpeciesTransport;
	this->flipOrientation = flipOrientation;
	this->system = system;
	this->tm = tm;
	this->reactantIndex = reactantIndex;
	this->excludedMappingIndices = excludedMappingIndices;
}

static bool isExplicitReactantMolecule(Molecule *molecule, MappingSet **mappingSets,
		int reactantIndex, const vector<int> &mappingIndices)
{
	if (!mappingSets || reactantIndex < 0 || !mappingSets[reactantIndex]) return false;
	MappingSet *set = mappingSets[reactantIndex];
	for (int index : mappingIndices) {
		if (index < 0 || static_cast<unsigned int>(index) >= set->getNumOfMappings()) continue;
		Mapping *mapping = set->get(index);
		if (mapping && mapping->getMolecule() == molecule) return true;
	}
	return false;
}

bool MoveTransformation::isExcludedMolecule(Molecule *mol, MappingSet **ms) const
{
	return isExplicitReactantMolecule(mol, ms, reactantIndex, excludedMappingIndices);
}

bool MoveTransformation::mapSpeciesMoleculeCompartment(
		Molecule *mol, Compartment *actualSource, Compartment *&mapped) const
{
	mapped = NULL;
	if (!mol || !newCompartment) return false;
	Compartment *src = sourceCompartment ? sourceCompartment : actualSource;
	Compartment *dst = newCompartment;
	Compartment *c = mol->getCompartment();
	if (!src || !c) return false;

	if (c == src) {
		mapped = dst;
		return true;
	}

	if (src->getSpatialDimensions() == 2 && dst->getSpatialDimensions() == 2) {
		Compartment *srcOut = src->getParent();
		Compartment *dstOut = dst->getParent();
		Compartment *dstIn = system ? system->getInsideCompartment(dst) : NULL;
		bool isSrcOut = (srcOut != NULL && c == srcOut);
		bool isSrcIn = (c->getParent() == src);
		if (flipOrientation) {
			if (isSrcOut) {
				if (!dstIn) return false;
				mapped = dstIn;
				return true;
			}
			if (isSrcIn) {
				if (!dstOut) return false;
				mapped = dstOut;
				return true;
			}
		} else {
			if (isSrcOut) {
				if (!dstOut) return false;
				mapped = dstOut;
				return true;
			}
			if (isSrcIn) {
				if (!dstIn) return false;
				mapped = dstIn;
				return true;
			}
		}
		return false;
	}

	return false;
}

// A population molecule stands for all the copies of its species, so moving it
// would move every copy at once.  Move one copy instead: take one from the
// source population and add one to the population of the same states in the
// destination compartment, creating that population if needed (#201).  The
// source is a reactant, so the firing updates its observables and reaction
// membership; the destination is not, so update it here.
static void moveOnePopulationCopy(Molecule *source, Compartment *destination)
{
	if (destination == NULL || source->getCompartment() == destination) return;
	MoleculeType *mt = source->getMoleculeType();
	const int nComps = mt->getNumOfComponents();
	Molecule *dest = NULL;
	for (int i = 0; i < mt->getMoleculeCount() && dest == NULL; i++) {
		Molecule *candidate = mt->getMolecule(i);
		if (candidate == source || !candidate->isAlive() ||
				candidate->getCompartment() != destination) continue;
		bool sameStates = true;
		for (int c = 0; c < nComps && sameStates; c++) {
			if (candidate->getComponentState(c) != source->getComponentState(c)) sameStates = false;
		}
		if (sameStates) dest = candidate;
	}
	if (dest == NULL) {
		dest = mt->genDefaultMolecule(destination);
		for (int c = 0; c < nComps; c++) dest->setComponentState(c, source->getComponentState(c));
		dest->setPopulation(0);
		mt->addMoleculeToRunningSystem(dest);
		System *system = mt->getSystem();
		if (system->isUsingComplex() && dest->getComplexID() >= 0)
			system->addComplexToSpeciesObservables(dest->getComplex());
	}
	source->decrementPopulation();
	dest->removeFromObservables();
	dest->incrementPopulation();
	dest->addToObservables();
	mt->updateRxnMembership(dest);
}

void MoveTransformation::apply(Mapping *m, MappingSet **ms)
{
    Molecule *primaryMol = m->getMolecule();

    if (primaryMol->isPopulationType()) {
        Compartment *destination = newCompartment;
        if (isSpeciesTransport &&
            !mapSpeciesMoleculeCompartment(primaryMol, primaryMol->getSpeciesCompartment(), destination)) {
            return;
        }
        moveOnePopulationCopy(primaryMol, destination);
        return;
    }

    if (isSpeciesTransport) {
        Compartment *actualSource = primaryMol->getSpeciesCompartment();
        list<Molecule *> members;
        Molecule::breadthFirstSearch(members, primaryMol, 1000000);
        vector<pair<Molecule *, Compartment *> > targets;
        targets.reserve(members.size());
        for (Molecule *mol : members) {
            Compartment *mapped = NULL;
            if (!mapSpeciesMoleculeCompartment(mol, actualSource, mapped)) {
                return;
            }
            targets.push_back(make_pair(mol, mapped));
        }
        for (size_t i = 0; i < targets.size(); ++i) {
            targets[i].first->setCompartment(targets[i].second);
        }
        invalidateMovedComplex(primaryMol);
        return;
    }

    Compartment *srcComp = primaryMol->getCompartment();
    primaryMol->setCompartment(newCompartment);

    if (!moveConnected) {
        invalidateMovedComplex(primaryMol);
        return;
    }

    list<Molecule *> members;
    Molecule::breadthFirstSearch(members, primaryMol, 1000000);

    for (Molecule *mol : members) {
		if (mol != primaryMol && !isExplicitReactantMolecule(mol, ms, reactantIndex, excludedMappingIndices) &&
				mol->getCompartment() == srcComp &&
                mol->getCompartment() != newCompartment) {
            mol->setCompartment(newCompartment);
        }
    }

    // All moved molecules share the same complex, so one call suffices
    invalidateMovedComplex(primaryMol);
}

void MoveTransformation::apply(Mapping *m, MappingSet **ms, string &logstr)
{
    Molecule *primaryMol = m->getMolecule();

    if (primaryMol->isPopulationType()) {
        Compartment *destination = newCompartment;
        if (!isSpeciesTransport ||
            mapSpeciesMoleculeCompartment(primaryMol, primaryMol->getSpeciesCompartment(), destination)) {
            moveOnePopulationCopy(primaryMol, destination);
        }
    } else if (isSpeciesTransport) {
        Compartment *actualSource = primaryMol->getSpeciesCompartment();
        list<Molecule *> members;
        Molecule::breadthFirstSearch(members, primaryMol, 1000000);
        vector<pair<Molecule *, Compartment *> > targets;
        targets.reserve(members.size());
        for (Molecule *mol : members) {
            Compartment *mapped = NULL;
            if (!mapSpeciesMoleculeCompartment(mol, actualSource, mapped)) {
                return;
            }
            targets.push_back(make_pair(mol, mapped));
        }
        for (size_t i = 0; i < targets.size(); ++i) {
            targets[i].first->setCompartment(targets[i].second);
        }
        invalidateMovedComplex(primaryMol);
    } else {
        Compartment *srcComp = primaryMol->getCompartment();
        primaryMol->setCompartment(newCompartment);

        if (!moveConnected) {
            invalidateMovedComplex(primaryMol);
        } else {
            list<Molecule *> members;
            Molecule::breadthFirstSearch(members, primaryMol, 1000000);

            for (Molecule *mol : members) {
				if (mol != primaryMol && !isExplicitReactantMolecule(mol, ms, reactantIndex, excludedMappingIndices) &&
					mol->getCompartment() == srcComp &&
                    mol->getCompartment() != newCompartment) {
                    mol->setCompartment(newCompartment);
                }
            }

            invalidateMovedComplex(primaryMol);
        }
    }

    if (!logstr.empty()) {
        logstr += " [\"Move\","
            + to_string(primaryMol->getUniqueID())
            + ",\"" + (newCompartment ? newCompartment->getId() : "") + "\"],\n";
    }
}

NFcore::Transformation * TransformationFactory::genMoveTransform(Compartment * newCompartment, bool moveConnected)
{
	return new MoveTransformation(newCompartment, moveConnected);
}

NFcore::Transformation * TransformationFactory::genMoveTransform(Compartment * newCompartment, TemplateMolecule * tm, bool moveConnected)
{
	return new MoveTransformation(newCompartment, tm, moveConnected);
}
