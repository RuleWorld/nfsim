/*
 * moleculeCreator.cpp
 *
 *  Created on: Mar 4, 2011
 *      Author: justin
 */

#include "moleculeCreator.hh"

using namespace NFcore;

MoleculeCreator::MoleculeCreator(
		TemplateMolecule           * _template_molecule,
		MoleculeType               * _molecule_type,
		vector < pair <int,int> >  & _component_states,
		Compartment *               _compartment   )
{
	template_molecule = _template_molecule;
	molecule_type     = _molecule_type;
	component_states  = _component_states;
	compartment       = _compartment;

	// is this a population type molecule?
	population_type   = molecule_type->isPopulationType();

	if ( population_type )
	{
		// Handle a population molecule...
		// try to find this molecule among those initiatize in seed species block:
		molecule_object = map_molecule();
	}

}



MoleculeCreator::~MoleculeCreator()
{

}


void
MoleculeCreator::create()
{

	if ( isPopulationType() )
	{
		// increment population
		molecule_object->incrementPopulation();
	}
	else
	{
		//Create the molecule
		molecule_object = molecule_type->genDefaultMolecule(compartment);

		//Set the component state values correctly
		for( comp_iter = component_states.begin();  comp_iter != component_states.end();  ++comp_iter )
		{
			molecule_object->setComponentState( (*comp_iter).first, (*comp_iter).second );
		}

		//Prep the molecule and enterinto the simulation
		molecule_type->addMoleculeToRunningSystemButDontUpdate( molecule_object );
	}

}


Molecule *
MoleculeCreator::create_molecule()
{

	if ( isPopulationType() )
	{
		// increment population
		molecule_object->incrementPopulation();
	}
	else
	{
		//Create the molecule
		molecule_object = molecule_type->genDefaultMolecule(compartment);

		//Set the component state values correctly
		for( comp_iter = component_states.begin();  comp_iter != component_states.end();  ++comp_iter )
		{
			molecule_object->setComponentState( (*comp_iter).first, (*comp_iter).second );
		}

		//Prep the molecule and enterinto the simulation
		molecule_type->addMoleculeToRunningSystemButDontUpdate( molecule_object );
	}

	// return a pointer to the new molecule, yeah!
	return molecule_object;
}

Molecule *
MoleculeCreator::create_molecule(Compartment *inheritedCompartment)
{
	if (isPopulationType()) {
		molecule_object->incrementPopulation();
	} else {
		Compartment *placement = compartment ? compartment : inheritedCompartment;
		molecule_object = molecule_type->genDefaultMolecule(placement);
		for (comp_iter = component_states.begin(); comp_iter != component_states.end(); ++comp_iter)
			molecule_object->setComponentState((*comp_iter).first, (*comp_iter).second);
		molecule_type->addMoleculeToRunningSystemButDontUpdate(molecule_object);
	}
	return molecule_object;
}

// AS2023 - alternate call sig to store a lof of the molecule
// creation event for later writing
Molecule *
MoleculeCreator::create_molecule(string &logstr)
{

	if ( isPopulationType() )
	{
		// increment population
		molecule_object->incrementPopulation();
	}
	else
	{
		//Create the molecule
		molecule_object = molecule_type->genDefaultMolecule(compartment);
		if (!logstr.empty()) {
			logstr += "          [\"Add\"," 
			   + to_string(molecule_object->getUniqueID())
			   + "," + to_string(molecule_object->getMoleculeType()->getTypeID())
		       + "],\n";
		}

		//Set the component state values correctly
		for( comp_iter = component_states.begin();  comp_iter != component_states.end();  ++comp_iter )
		{
			molecule_object->setComponentState( (*comp_iter).first, (*comp_iter).second );
			if (!logstr.empty()) {
			logstr += "          [\"StateChange\"," 
			   + to_string(molecule_object->getUniqueID())
			   + "," + to_string((*comp_iter).first)
			   + "," + to_string((*comp_iter).second)
		       + "],\n";
			}
		}

		//Prep the molecule and enterinto the simulation
		molecule_type->addMoleculeToRunningSystemButDontUpdate( molecule_object );
	}

	// return a pointer to the new molecule, yeah!
	return molecule_object;
}

Molecule *
MoleculeCreator::create_molecule(string &logstr, Compartment *inheritedCompartment)
{
	if (isPopulationType()) {
		molecule_object->incrementPopulation();
	} else {
		Compartment *placement = compartment ? compartment : inheritedCompartment;
		molecule_object = molecule_type->genDefaultMolecule(placement);
		if (!logstr.empty()) {
			logstr += "          [\"Add\"," + to_string(molecule_object->getUniqueID()) + "," +
				to_string(molecule_object->getMoleculeType()->getTypeID()) + "],\n";
		}
		for (comp_iter = component_states.begin(); comp_iter != component_states.end(); ++comp_iter) {
			molecule_object->setComponentState((*comp_iter).first, (*comp_iter).second);
		}
		molecule_type->addMoleculeToRunningSystemButDontUpdate(molecule_object);
	}
	return molecule_object;
}

Molecule *
MoleculeCreator::get_population_pointer() const
{
	if ( population_type )
	{
		return molecule_object;
	}
	else
	{
		return NULL;
	}
}

Molecule *
MoleculeCreator::map_molecule()
{
	Molecule * mol;
	Molecule * found_mol = NULL;
	int        im, n_mol;

	n_mol = molecule_type->getMoleculeCount();
	for ( im = 0; im < n_mol; ++im )
	{
		mol = molecule_type->getMolecule( im );
		if ( mol->isAlive() )
		{
			if ( template_molecule->compare( mol ) )
			{
				if ( found_mol != NULL )
				{
					// bngsim: throw, where exit(1) ended the embedding process.
					const string msg = "!! While initializing MoleculeCreator: a rule makes a molecule of"
						" population type " + molecule_type->getName() + ", and more than one seed"
						" species of that type matches what it makes.";
					cerr << msg << endl;
					throw std::runtime_error( msg );
				}
				// save this molecule pointer
				found_mol = mol;
			}
		}
	}

	if ( found_mol == NULL )
	{
		// bngsim: a population the seed species do not list starts at 0, as
		// in BioNetGen's network, where upstream exited and asked for a seed
		// species of count 0. Made here, before the system is prepared, as
		// the seed species block makes one. A population type has no
		// components (the reader refuses one that has), so there are no
		// states to set.
		found_mol = molecule_type->genDefaultMolecule( compartment );
		found_mol->setPopulation( 0 );
	}

	return found_mol;
}
