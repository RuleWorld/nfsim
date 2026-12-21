#include "reactantList.hh"


using namespace NFcore;

ReactantList::ReactantList(unsigned int reactantIndex, TransformationSet *ts,
		unsigned int init_capacity, System *system)
{
	this->anyMultiMoleculeComplex = false;
	this->distinctAtTopologyGen = 0;
	this->rootType = 0;
	if (ts != 0 && ts->getTemplateMolecule(reactantIndex) != 0)
		this->rootType = ts->getTemplateMolecule(reactantIndex)->getMoleculeType();
	this->mutationGen = 1;
	this->cachedDistinctComplexCount = -1;
	this->cachedDistinctComplexMutationGen = 0;
	this->cachedDistinctComplexTopologyGen = 0;

	this->n_mappingSets = 0;
	this->capacity = init_capacity;
	this->reactantIndex = reactantIndex;
	this->ts=ts;
	this->system=system;
	this->mappingSets = new MappingSet *[init_capacity];
	this->msPositionMap = new unsigned int [init_capacity];
	for(int i=0; i<this->capacity; i++)
	{
		mappingSets[i]=ts->generateBlankMappingSet(reactantIndex,i);
		msPositionMap[i]=i;
	}
}

ReactantList::~ReactantList()
{
	for(int i=0; i<capacity; i++)
	{
		delete mappingSets[i];
		msPositionMap[i]=0;
	}
	delete [] mappingSets;
	delete [] msPositionMap;
	this->n_mappingSets = 0;
	this->capacity = 0;
}


// The pick draws from the owning System's generator, the same stream as the
// waiting time and the choice of reaction (issues #124, #125).
void ReactantList::pickRandom(MappingSet *&ms, NfsimRNG &rng)
{
	unsigned int rand = rng.random_int(0,n_mappingSets);
	ms = mappingSets[rand];
}


void ReactantList::pickRandomFromPopulation(MappingSet *&ms, NfsimRNG &rng)
{
	int rand = rng.random_int(0, getPopulation());

	int cum = 0;
	int ii = 0;
	while ( ii < n_mappingSets )
	{
		cum += mappingSets[ii]->getPopulation();
		if ( cum > rand ) break;
		++ii;
	}
	// A bit of error checking
	if ( ii == n_mappingSets )
	{
		cerr<<"!! Some problem picking population-weighted mappingSets from ReactionList!" << endl;
		exit(1);
	}
	ms = mappingSets[ii];
}


int ReactantList::getPopulation() const
{
	int pop = 0;
	for ( int ii=0;  ii < n_mappingSets;  ++ii )
	{
		pop += mappingSets[ii]->getPopulation();
	}
	return pop;
}


MappingSet * ReactantList::pushNextAvailableMappingSet()
{
	bool profile = system != 0 && system->isProfileReactionActive();
	if (profile) system->recordProfileMappingPush();

	//Check if we are going to exceed capacity
	if(n_mappingSets>=capacity)
	{
		int oldCapacity = capacity;
		ProfileTime profileStart = profile ? profileNow() : ProfileTime();
		int newCapacity;
		if(capacity>400000) {
			newCapacity = capacity+50000;
		} else {
			newCapacity=capacity*2;
		}

		//Copy everything over to new arrays that are double the size
		MappingSet ** new_mappingSets = new MappingSet *[newCapacity];
		unsigned int * new_msPositionMap = new unsigned int [newCapacity];
		for(int i=0; i<capacity; i++)  {
			new_mappingSets[i] = mappingSets[i];
			new_msPositionMap[i] = msPositionMap[i];
		}
		for(int i=capacity; i<newCapacity; i++)  {
			new_mappingSets[i] = ts->generateBlankMappingSet(reactantIndex, i);
			new_msPositionMap[i] = i;
		}

		//Swap the copied data with the real data and double the capacity
		delete [] mappingSets;
		delete [] msPositionMap;
		mappingSets = new_mappingSets;
		msPositionMap = new_msPositionMap;
		capacity=newCapacity;
		if (profile)
			system->recordProfileReactantListExpansion(
					static_cast<unsigned long long>(newCapacity - oldCapacity),
					profileElapsedSeconds(profileStart));
	}

	//Increase the number of reactants, and return the activated mappingSet
	n_mappingSets++;
	++mutationGen;


	//cout<<"pushing onto list."<<endl;
	//this->printDetails();

	return mappingSets[n_mappingSets-1];
}


void ReactantList::popLastMappingSet()
{
	if(n_mappingSets<=0) {
		printDetails();
		cout.flush();
		cerr<<"Trying to pop from an empty ReactantList!!"<<endl;
		exit(1);
	}
	if (system != 0 && system->isProfileReactionActive())
		system->recordProfileMappingPop();

	//Clear out the mappingSet (just in case) and decrease the count
	unsigned int clone = mappingSets[n_mappingSets-1]->getClonedMapping();
	mappingSets[n_mappingSets-1]->clear();
	n_mappingSets--;
	++mutationGen;

	if(clone!=MappingSet::NO_CLONE) {
		this->removeMappingSet(clone);
	}
}



MappingSet * ReactantList::getMappingSet(unsigned int mappingSetId) const {

	//Get the mappingSet position
	int pos = msPositionMap[mappingSetId];

	//might want to do some error checking here to be safe, but oh well.

	//give the mapping set back
	return mappingSets[pos];

}

MappingSet * ReactantList::getWriteableMappingSet(unsigned int mappingSetId) {

	//Get the mappingSet position
	int pos = msPositionMap[mappingSetId];

	//might want to do some error checking here to be safe, but oh well.

	//give the mapping set back
	return mappingSets[pos];

}

MappingSet * ReactantList::getMappingSetByIndex(unsigned int index) const {
	if (index < n_mappingSets) {
		return mappingSets[index];
	}
	return NULL;
}

void ReactantList::removeMappingSet(unsigned int mappingSetId)
{
	//Make sure this mappingSet is not empty
	if(n_mappingSets==0) {
		printDetails();
		cout.flush();
		cerr<<"Trying to remove from an empty ReactantList!!"<<endl;
		exit(1);
	}
	if (system != 0 && system->isProfileReactionActive())
		system->recordProfileMappingRemove();

	//First, get the position of the mappingSet we need to remove
	int pos = msPositionMap[mappingSetId];

	//Make sure the position is valid (not out of bounds of the List)
	if(pos+1>(n_mappingSets)) {
		cout<<"Error in ReactantList:  you can't remove a mappingSet that has been cleared! (trying to remove: "<< mappingSetId << " in pos " << pos <<" but size is: "<<size()<<endl;
		printDetails();

		return;
	}

	//If the array has only one element, or we just happened to select the last element,
	//then just remove the last element without a swap
	if( pos+1 == (n_mappingSets) ) {
		popLastMappingSet();
		return;
	}

	//Otherwise, we have to swap with the last element in the list
	MappingSet *tempMappingSet = mappingSets[pos];
	mappingSets[pos] = mappingSets[n_mappingSets-1];
	mappingSets[n_mappingSets-1] = tempMappingSet;

	//Careful here!  We have to swap values in the msPositionMap
	//so that msPositionMap[mappingId] points correctly to where
	//that MappingSet now lives.  Notice that this is a different
	//swap than above in the MappingSets array!
	msPositionMap[mappingSetId] = n_mappingSets-1;
	msPositionMap[mappingSets[pos]->getId()] = pos;

	//Remember to remove
	n_mappingSets--;
	++mutationGen;

	//Make sure we clear what we don't need
	unsigned int clone = tempMappingSet->getClonedMapping();
	tempMappingSet->clear();



	//Now, IF this mapping set had a clone, we have to remove it as well
	if(clone!=MappingSet::NO_CLONE) {
		this->removeMappingSet(clone);
	}
}


void ReactantList::printDetails() const
{
	//Used for debuggin'...
	cout<<"ReactantList that contains: "<<size()<<" MappingSets and has a capacity for "<<capacity<<" total sets."<<endl;

	for(int i=0; i<capacity; i++)
	{
		if(i<10) cout<<" ";
		cout<<"["<<i<<"]: "<<msPositionMap[i];
		if(i<(n_mappingSets)) {
			//cout<<"\t\tpos="<<i<<"(mol=";
			//if(mappingSets[i]->get(0)!=NULL) {
				cout<<"\t\tpos="<<i<<"(mol="<<mappingSets[i]->get(0)->getMolecule()->getUniqueID()<<") ";
			//}
		}

		if(i==n_mappingSets-1) cout<<"  _"<<endl;
		else cout<<endl;
		mappingSets[i]->printDetails();
	}
	cout<<endl;
}

void ReactantList::markMayShareComplexes()
{
	// with a System, mayShareComplexes() sees each merge that matters itself
	if (system == 0) anyMultiMoleculeComplex = true;
}

bool ReactantList::mayShareComplexes() const
{
	if (anyMultiMoleculeComplex) return true;
	if (system == 0) return false;
	uint64_t mergedAt = rootType != 0
		? rootType->getLastMergeTopologyGeneration()
		: system->getComplexTopologyGeneration();
	return mergedAt > distinctAtTopologyGen;
}

void ReactantList::noteDistinctComplexes(uint64_t topoGen)
{
	if (system == 0) return;
	anyMultiMoleculeComplex = false;
	distinctAtTopologyGen = topoGen;
}
