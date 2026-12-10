

#include "mappingGenerator.hh"


using namespace NFcore;


MapGenerator::MapGenerator(unsigned int mappingIndex, bool tag)
{
	this->mappingIndex = mappingIndex;
	this->tag = tag;
}

bool MapGenerator::map(MappingSet *mappingSet, Molecule *molecule)
{
	mappingSet->set(mappingIndex,molecule);
	return true;
}
