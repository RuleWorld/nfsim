

#include "mappingGenerator.hh"


using namespace NFcore;


MapGenerator::MapGenerator(unsigned int mappingIndex, Kind kind)
{
	this->mappingIndex = mappingIndex;
	this->kind = kind;
}

bool MapGenerator::map(MappingSet *mappingSet, Molecule *molecule)
{
	mappingSet->set(mappingIndex,molecule);
	return true;
}
