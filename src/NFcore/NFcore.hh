/*! \file NFcore.hh
    \brief Contains declarations of core NFsim classes
*/
#ifndef NFCORE_HH_
#define NFCORE_HH_

//Include stl IO and string functionality
#include <iostream>
#include <fstream>
#include <string>

//Include stl containers
#include <vector>
#include <list>
#include <queue>
#include <map>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
#include <set>
#include <cstdint>
#include <functional>
// Include various NFsim classes from other files
#include "../NFscheduler/NFstream.h"
#include "../NFutil/NFutil.hh"
#include "../NFutil/nfsim_rng.h"
#include "../NFreactions/NFreactions.hh"
#include "moleculeLists/moleculeList.hh"
#include "../NFfunction/NFfunction.hh"
#include "../NFoutput/NFoutput.hh"
#include "reactionSelector/reactionSelector.hh"


#include "templateMolecule.hh"
#include "observable.hh"
#include "energyPattern.hh"
#include "profile.hh"

#define DEBUG 0   			// Set to 1 to display all debug messages
#define BASIC_MESSAGE 0		// Set to 1 to display basic messages (eg runtime)

// debug nauty?
#define DEBUG_NAUTY 0

using namespace std;

//!  Contains the primary classes and functions of NFsim
/*!
  This namespace contains all the basic components needed for a typical simulation
  in NFsim.  The main classes are  defined in the NFcore.hh header file for convenience, but
  the actual definitions are in the appropriately named cpp files.  Additional classes in
  the NFcore namespace for handling reactions, functions, modules, and other features are
  spread throughout the code.  When developing NFsim, it is advisable to work in this namespace
  if you are working on core NFsim functionality.  If, instead, you are merely putting in
  an add on or manipulating a System, you should create a new namespace.
  @author Michael Sneddon
*/
namespace NFcore
{

	//Forward declarations to deal with cyclic dependencies
	class MapGenerator;
	class MappingSet;
	class Mapping;
	class ReactantList;
	class TransformationSet;
	class MoleculeList;

	class GlobalFunction;
	class CompositeFunction;
	//class FunctionReference;
	class LocalFunction;

	class Outputter;
	class DumpMoleculeType;
	class DumpSystem;

	class TemplateMolecule;
	class Observable;
	class MoleculesObservable;
	class SpeciesObservable;
	
	class Compartment;  /* spatial compartment for cBNGL models */
	class EnergyFunction;  /* energy-based BNG support */

	/*****************************************
	 * Class declarations
	 *    Here is the list of classes that are defined in this
	 *    header file and are used throughout the NFsim program
	 */

	class System;  /* the system that contains necessary information to set up,
	                  run, and output results of the simulation */

	class MoleculeType;  /* indicates the "type" of molecule */
	class Molecule;  /* the actual class that represents instances of a molecule */
	//class TemplateMolecule; /* used to determine if a molecule matches a particular pattern
	//                           think of these as regular expressions for molecule comparison */

	class ReactionClass; /* defines a reaction class, (in other words, a rxn rule) */

	/* Simple compact EnergyPattern forward rules with the same partner
	 * molecule/component have identical partner-side eligibility.  Keep that
	 * eligibility once per molecule type instead of allocating one MappingSet
	 * and one pointer list per reaction.  MappingSets used by the reaction
	 * transformation itself remain per-reaction scratch objects. */
	class CompactPartnerPool;

	/* Endpoint state changes exposed by compact EnergyPattern reactions.  The
	 * descriptor is built once per fired reaction and reused while its direct
	 * product molecules refresh membership. */
	struct IncrementalMembershipChange {
		IncrementalMembershipChange() :
			moleculeType1(0), componentIndex1(-1), isBoundAfter1(false),
			moleculeType2(0), componentIndex2(-1), isBoundAfter2(false) {}
		MoleculeType *moleculeType1;
		int componentIndex1;
		bool isBoundAfter1;
		MoleculeType *moleculeType2;
		int componentIndex2;
		bool isBoundAfter2;
	};

	class Observable;  /* object that moniters counts of things we want to keep track of */

	class Complex;  /* collection of molecules that are bonded to each
						other and whose membership dynamically can change*/

	class ComplexList;  /* a container class to organize complexes */

	class ReactantList;

	class ReactionSelector;

	class SystemSnapshot;

	/* Compact sorted membership IDs. Reaction membership is usually empty or
	 * contains one mapping per molecule, while std::set stores tree metadata for
	 * every reaction slot and mapping. Keep the first ID inline and allocate an
	 * overflow array only when a reaction has multiple mappings. */
	class MappingIdSet {
		public:
			class iterator {
				friend class MappingIdSet;
				MappingIdSet *owner;
				unsigned int index;
				iterator(MappingIdSet *owner, unsigned int index)
					: owner(owner), index(index) {}
				public:
					iterator() : owner(0), index(0) {}
					int& operator*() const { return owner->valueAt(index); }
					iterator& operator++() { ++index; return *this; }
					bool operator==(const iterator &other) const {
						return owner == other.owner && index == other.index;
					}
					bool operator!=(const iterator &other) const {
						return !(*this == other);
					}
			};

			class const_iterator {
				friend class MappingIdSet;
				const MappingIdSet *owner;
				unsigned int index;
				const_iterator(const MappingIdSet *owner, unsigned int index)
					: owner(owner), index(index) {}
				public:
					const_iterator() : owner(0), index(0) {}
					const int& operator*() const { return owner->valueAt(index); }
					const_iterator& operator++() { ++index; return *this; }
					bool operator==(const const_iterator &other) const {
						return owner == other.owner && index == other.index;
					}
					bool operator!=(const const_iterator &other) const {
						return !(*this == other);
					}
			};

			MappingIdSet()
				: firstId(-1), extraIds(0), extraSize(0), extraCapacity(0) {}
			MappingIdSet(const MappingIdSet &other)
				: firstId(other.firstId), extraIds(0),
				  extraSize(other.extraSize), extraCapacity(0) {
				if (extraSize > 0) {
					extraCapacity = extraSize;
					extraIds = new int[extraCapacity];
					for (unsigned int i = 0; i < extraSize; ++i)
						extraIds[i] = other.extraIds[i];
				}
			}
			~MappingIdSet() { delete [] extraIds; }

			MappingIdSet& operator=(const MappingIdSet &other) {
				if (this == &other) return *this;
				clear();
				firstId = other.firstId;
				if (other.extraSize > 0) {
					extraCapacity = other.extraSize;
					extraSize = other.extraSize;
					extraIds = new int[extraCapacity];
					for (unsigned int i = 0; i < extraSize; ++i)
						extraIds[i] = other.extraIds[i];
				}
				return *this;
			}

			bool empty() const { return firstId < 0; }
			size_t size() const {
				return empty() ? 0 : static_cast<size_t>(extraSize + 1);
			}
			iterator begin() { return iterator(this, 0); }
			iterator end() { return iterator(this, static_cast<unsigned int>(size())); }
			const_iterator begin() const { return const_iterator(this, 0); }
			const_iterator end() const {
				return const_iterator(this, static_cast<unsigned int>(size()));
			}
			void clear() {
				firstId = -1;
				extraSize = 0;
				delete [] extraIds;
				extraIds = 0;
				extraCapacity = 0;
			}

			pair<iterator, bool> insert(int id) {
				if (empty()) {
					firstId = id;
					return make_pair(iterator(this, 0), true);
				}
				if (id == firstId)
					return make_pair(iterator(this, 0), false);
				if (id < firstId) {
					int oldFirstId = firstId;
					firstId = id;
					insertExtra(oldFirstId);
					return make_pair(iterator(this, 0), true);
				}
				unsigned int position = lowerBoundExtra(id);
				if (position < extraSize && extraIds[position] == id)
					return make_pair(iterator(this, position + 1), false);
				insertExtraAt(position, id);
				return make_pair(iterator(this, position + 1), true);
			}

			size_t erase(int id) {
				if (empty()) return 0;
				if (id == firstId) {
					if (extraSize == 0) {
						firstId = -1;
						return 1;
					}
					firstId = extraIds[0];
					for (unsigned int i = 1; i < extraSize; ++i)
						extraIds[i - 1] = extraIds[i];
					--extraSize;
					return 1;
				}
				if (id < firstId) return 0;
				unsigned int position = lowerBoundExtra(id);
				if (position == extraSize || extraIds[position] != id)
					return 0;
				for (unsigned int i = position + 1; i < extraSize; ++i)
					extraIds[i - 1] = extraIds[i];
				--extraSize;
				return 1;
			}

		private:
			int& valueAt(unsigned int index) {
				return index == 0 ? firstId : extraIds[index - 1];
			}
			const int& valueAt(unsigned int index) const {
				return index == 0 ? firstId : extraIds[index - 1];
			}
			unsigned int lowerBoundExtra(int id) const {
				unsigned int position = 0;
				while (position < extraSize && extraIds[position] < id)
					++position;
				return position;
			}
			void ensureExtraCapacity(unsigned int required) {
				if (required <= extraCapacity) return;
				unsigned int newCapacity = extraCapacity == 0 ? 2 : extraCapacity * 2;
				while (newCapacity < required) newCapacity *= 2;
				int *newIds = new int[newCapacity];
				for (unsigned int i = 0; i < extraSize; ++i)
					newIds[i] = extraIds[i];
				delete [] extraIds;
				extraIds = newIds;
				extraCapacity = newCapacity;
			}
			void insertExtraAt(unsigned int position, int id) {
				ensureExtraCapacity(extraSize + 1);
				for (unsigned int i = extraSize; i > position; --i)
					extraIds[i] = extraIds[i - 1];
				extraIds[position] = id;
				++extraSize;
			}
			void insertExtra(int id) {
				insertExtraAt(lowerBoundExtra(id), id);
			}

			int firstId;
			int *extraIds;
			unsigned int extraSize;
			unsigned int extraCapacity;
	};


	//exception for the handling of local functions and mapping sets
	class LocalFunctionException: public exception
	{
	public:
		void setType1_Mol(MoleculeType ** type1_Mol, int n_type1_Mol){
			this->n_type1_Mol = n_type1_Mol;
			this->type1_Mol = type1_Mol;
		}

		MoleculeType** getType1_Mol() const{
			return type1_Mol;
		}

		void setIndex(const int index){
			this->index = index;
		}

		int getIndex() const{
			return index;
		}

		int get_n_type1_Mol() const{
			return n_type1_Mol;
		}

		virtual const char* what() const throw()
  		{
    		return "Species scope parameter exception";
  		}

  	private:
		MoleculeType** type1_Mol;
		int n_type1_Mol;
		int index;




	};

	//!  Container to organize all system complexes.
	/*!
	    @author Justin Hogg
	*/
	class ComplexList
	{
		public:
		    // constructor, destructor..
			ComplexList();
			~ComplexList();

			// initialize, queries, etc
			bool isUsingComplex ( ) const { return useComplex; }
            void setUseComplex ( bool _useComplex ) { useComplex = _useComplex; }
            void setSystem ( System * _sys ) { sys = _sys; }

            // core methods of this class
			int createComplex(Molecule * m);
			Complex * getComplex(int ID_complex) const { return allComplexes.at(ID_complex); };
			Complex * getNextAvailableComplex();
			void notifyThatComplexIsAvailable(int ID_complex);

			// output and printing
			void printAllComplexes();
			void purgeAndPrintAvailableComplexList(); /*< ONLY USE FOR DEBUG PURPOSES, AS THIS DELETES ALL COMPLEX BOOKKEEPING */
			void clearAllComplexes(); /*< Removes and deletes all complexes from the list */
			void outputComplexSizes(double cSampleTime);
			void outputMoleculeTypeCountPerComplex(MoleculeType *m);
			double outputMeanCount(MoleculeType *m);
			double calculateMeanCount(MoleculeType *m);

            // a public iterator:
			// sets an iternal iterator to the beginning of the vector
			void resetComplexIter() {  complexIter_public = allComplexes.begin();  };

			// returns the next complex ptr on the vector and increments iterator.  Returns 0 if at the end of the vector.
			Complex * nextComplex() {  return (complexIter_public < allComplexes.end() ? *complexIter_public++ : 0);  };


		protected:
			vector <Complex * > allComplexes;         /*!< container of all complexes in the simulation */
			queue <int> nextAvailableComplex;         /*!< queue tells us which complexes can be used next */

			System * sys;                             /* pointer to the system which this ComplexList belongs to */
			bool useComplex;                          /* true if the system is tracking complexes */

		private:
			vector <Complex *>::iterator  complexIter;         /* to iterate over allComplexes */
			vector <Complex *>::iterator  complexIter_public;  /* to iterator over allComplexes, associated with public iterator */
	};



	//!  The main class that begins and runs simulations
	/*!
	   This class is what runs the actual simulation.  It keeps lists of
	   all MoleculeTypes that exist and all Reactions that can operate
	   on those moleculeTypes.  It also contains the function (named sim)
	   which runs the main simulation loop.  To create a new System,
	   first add all MoleculeTypes, all reactions, then call the function
	   prepareForSimulation().  Then call the sim function as many times
	   as you like.  Output is printed to the given output file and lists
	   all observables per time according to how often you want values
	   recorded.
	   @author Michael Sneddon
	 */
	class System
	{
	
		// _NETGEN_
	    // Netgen is a system wrapper for network generation and
		// needs access to protected elements of System.
		friend class Netgen;

		public:

			/*!
				 creates a system with the given name that does not
				 keep track dynamically of complex formation
			 */
			System(string name);

			/*!
				 creates a system that keeps track of complex formation if
				 the setComplex parameter is set to true
			 */
			System(string name, bool useComplex);

			/*!
				creates a system that keeps track of complex formation if
				the setComplex parameter is set to true
			*/
			System(string name, bool useComplex, int globalMoleculeLimit);

			/*!
				 destroys the system and cleans up all memory associated with it
			 */
			~System();

			// Basic functions to get the properties and objects of the system
			string getName() const { return name; };
			//! Throws unless name is safe in a file name NFsim builds from it.
			static void validateOutputName(const string &name);
			bool isUsingComplex() { return useComplex; };   // NETGEN -- is this needed?
			void setUsingComplex(bool val);  // Added to enable auto-enabling complex bookkeeping for Species observables
			/* Whether a firing can change matches anywhere in a complex, through
			 * a rule or Molecules observable with a disjoint pattern such as
			 * A().B(), or a MoveConnected transport, so that traversal of the
			 * products must not stop at a fixed depth. */
			bool needsWholeComplexTraversal() const;
			bool isOutputtingBinary() { return useBinaryOutput; };
			double getCurrentTime() const { return current_time; };
			double *getCurrentTimePointer() { return &current_time; };
			/* Set the absolute simulation time before prepareForSimulation(). */
			void setCurrentTime(double time);
			int getGlobalMoleculeLimit() const { return globalMoleculeLimit; };

			void setHasTimeDependentFunctions(bool val) { hasTimeDependentFunctions = val; }
			bool getHasTimeDependentFunctions() const { return hasTimeDependentFunctions; }

			/* Functions that read time(), directly or through another function.
			   NFinput refuses a rate law that uses one (RuleWorld/nfsim#112). */
			void markFunctionReadsTime(const string& name) { timeReadingFunctions.insert(name); }
			void addFunctionReference(const string& name, const string& referenced) {
				functionReferences[name].push_back(referenced);
			}
			bool functionReadsTime(const string& name) const;

			/* Tables (TFUN) indexed by time.  A table changes its value at its
			   breakpoints whether or not a reaction fires, so for each table a
			   rate law reads, the simulation loops stop at its breakpoints, and
			   where a linear one ramps, integrate the propensity (#142). */
			void addTimeTable(const string& name, const vector<double>& xs, bool linear);
			bool functionReadsTimeTable(const string& name) const;
			void useTimeTablesReadBy(const string& functionName);

			int getMolObsCount(int moleculeTypeIndex, int observableIndex) const;
			Observable * getObservableByName(const string& obsName);
			/* Index-based access to the ordered output observable list. Allows
			 * in-process / library callers to enumerate observables and read
			 * their counts without going through the file/stream output path.
			 * Both methods are pure read access into the existing obsToOutput
			 * vector and do not change simulation behavior. */
			int getNumOfObsForOutput() const { return static_cast<int>(obsToOutput.size()); }
			Observable * getObsForOutput(int index) const { return obsToOutput.at(index); }
			bool getOnTheFlyObservables() const { return onTheFlyObservables; }
			double getAverageGroupValue(string groupName, int valIndex);
			
			/* Compartment management for cBNGL */
			Compartment * getCompartment(string id) const;
			Compartment * getInsideCompartment(Compartment *surface) const;
			void addCompartment(Compartment* comp);
			bool hasStaticUnitSizedCompartments() const;
			int getNumCompartments() const { return compartments.size(); }
			Compartment * getDefaultCompartment() const;  // For backwards compatibility
			void setHasSpeciesCompartmentPatterns(bool val) { hasSpeciesCompartmentPatternsFlag = val; }
			bool hasSpeciesCompartmentPatterns() const { return hasSpeciesCompartmentPatternsFlag; }
			/* true once a 2-D compartment is added (compartments are added at load) */
			bool hasSurfaceCompartment() const { return hasSurfaceCompartmentFlag; }

			/* Energy-based BNG (eBNGL) support */
			void setEnergyFunction(EnergyFunction *ef) { energyFunction = ef; }
			EnergyFunction * getEnergyFunction() const { return energyFunction; }

			void setNumberPerQuantityUnit(double val) { numberPerQuantityUnit = val; }
			double getNumberPerQuantityUnit() const { return numberPerQuantityUnit; }

			ReactionClass *getReaction(int rIndex) { return allReactions.at(rIndex); };
			vector <ReactionClass *> getAllReactions () { return allReactions; };
			int getNumOfReactions() const { return (int)allReactions.size(); };
			ReactionClass * getReactionByName(string name);

			MoleculeType * getMoleculeType(int mtIndex) { return allMoleculeTypes.at(mtIndex); };
			MoleculeType * getMoleculeTypeByName(string name);
			int getNumOfMoleculeTypes() { return allMoleculeTypes.size(); };
			Molecule * getMoleculeByUid(int uid);
			// AS2023 - this is added to allow for the suppression of warnings if the
			// molecule with the UID doesn't exist
			Molecule * getMoleculeByUid(int uid, bool warn);
		    int getNumOfMolecules();

			//Functions used when setting up the system.  Note that most of these methods
			//are called automatically when you create an object (notable exception are
			//reactions), so use these methods with caution!  You probably don't need to
			//use them!
			int addMoleculeType(MoleculeType *moleculeType);
			void addReaction(ReactionClass *reaction);
			void addNecessaryUpdateReaction(ReactionClass *reaction);
			// NETGEN
			//int createComplex(Molecule * m);

			bool addGlobalFunction(GlobalFunction *gf);
			GlobalFunction * getGlobalFunctionByName(string fName);
			bool addCompositeFunction(CompositeFunction *cf);
			CompositeFunction * getCompositeFunctionByName(string fName);
			void finalizeCompositeFunctions();

			void printAllFunctions();

			bool saveSpecies() { return saveSpecies(string(name+"_nf.species")); };
			bool saveSpecies(const string& filename);

			// AS2023 - this gets set up by rxnlog argument and enables the logging
			// of each firing in the system 
			bool getReactionTrackingStatus() { return reactionTrackingEnabled; };
			void setReactionTrackingStatus(bool status) { reactionTrackingEnabled = status; };

			LocalFunction * getLocalFunctionByName(string fName);
			//bool addFunctionReference(FunctionReference *fr);

			/* once all elements are added, we need to prepare and initialize for simulations */
			void prepareForSimulation();


			void setUniversalTraversalLimit(int utl);


			void setEvaluateComplexScopedLocalFunctions( bool val ) { evaluateComplexScopedLocalFunctions = val; };
			bool getEvaluateComplexScopedLocalFunctions( ) const { return evaluateComplexScopedLocalFunctions; };

			/* tell the system where to ouptut results*/
			void setOutputToBinary();
			void registerOutputFileLocation(const string& filename);
			/* reaction firings are output to this file
			 * if any reaction has tag flag set to 1 */
			void registerReactionFileLocation(const string& filename);
			/* Connected reactions upon each reaction firing are written to this location */
			void registerConnectedRxnFileLocation(const string& filename);
			/* Connected reactions for each reaction as calculated are written to this location */
			void registerListOfConnectedRxnFileLocation(const string& filename);
			/* list of molecule types and reaction firing counts are stored in these files */
			void registerMoleculeTypeFileLocation(const string& filename);
			void registerRxnListFileLocation(const string& filename);


			void setDumpOutputter(DumpSystem *ds);
			void tryToDump();

			void turnOnGlobalFuncOut() { this->outputGlobalFunctionValues=true; };
			void turnOffGlobalFuncOut() { this->outputGlobalFunctionValues=false; };

			/* once all elements are added, we need to prepare and initialize for simulations */
			void tagReaction(unsigned int rID);



			void addLocalFunction(LocalFunction *lf);
			void getLocalFunction(string funcName) const { cout<<"getLocalFunction not yet implemented."<<endl;exit(1);};


			/* functions to output simulation properties to the registered file*/
			void outputAllObservableNames();
			void outputAllObservableCounts();
			void outputAllObservableCounts(double cSampleTime);
			void outputAllObservableCounts(double cSampleTime,int eventCounter);
			void outputAllMoleculeTypes();
			void outputAllRxnFiringCounts();
			int getNumOfSpeciesObs() const;
			Observable * getSpeciesObs(int index) const;

			// Count a complex into, or out of, the observables counted per
			// complex (Species observables, and Molecules observables with a
			// {MatchOnce} pattern), for a complex added or taken out between
			// firings. A firing counts its own complexes.
			void addComplexToSpeciesObservables(Complex *c);
			void removeComplexFromSpeciesObservables(Complex *c);

			void saveConcentrations();
			void resetConcentrations();
			void addConcentration(const string& speciesPattern, int count);
			void destroyAllMolecules();
			void recalculateAllObservables();
			void updateAllReactionPropensities();

			/* functions that print out other information to the console */
			// NETGEN
			//void printAllComplexes();
			void printAllReactions();
			void printIndexAndNames();
			void printAllMoleculeTypes();

			void printAllObservableCounts();
			void printAllObservableCounts(double cSampleTime);
			void printAllObservableCounts(double cSampleTime,int eventCounter);

			// NETGEN
			//void purgeAndPrintAvailableComplexList(); /*< ONLY USE FOR DEBUG PURPOSES, AS THIS DELETES ALL COMPLEX BOOKKEEPING */
			//void outputComplexSizes(double cSampleTime);
			//void outputMoleculeTypeCountPerComplex(MoleculeType *m);
			//double outputMeanCount(MoleculeType *m);
			//double calculateMeanCount(MoleculeType *m);

			void update_A_tot(ReactionClass *r, double old_a, double new_a);
			void beginDeferredMembershipPropensityUpdates();
			void deferMembershipPropensityUpdate(ReactionClass *r);
			void deferCompactPartnerPoolUpdate(
					CompactPartnerPool *pool, int oldPoolSize, int newPoolSize);
			void endDeferredMembershipPropensityUpdates();
			bool isDeferringMembershipPropensityUpdates() const {
				return deferringMembershipPropensityUpdates;
			}

			/* A firing takes its product molecules out of their observables,
			 * transforms them, and puts them back. Between the two, the observable
			 * counts are of a state the system is never in: an observable a single
			 * molecule keeps nonzero reads 0, and a rate law that divides by it is
			 * NaN, which a_tot - old + new then keeps for good (issue #115).
			 *
			 * A rate law can be negative there too, where it is not in any state
			 * the system reaches, which ends the run.
			 *
			 * So is the state while the products are put back in their reactions,
			 * one molecule at a time: kd/Xp with TotalRate is infinite once Xp is
			 * 0 and before X has left the rule's reactants.
			 *
			 * From the products leaving the observables until they are back in
			 * their reactions, the update of a reaction whose rate reads an
			 * observable is held: the reaction is noted, once, and its rate is not
			 * computed, so the propensity it holds stays the one the selector has
			 * for it. At the end each noted reaction's propensity is computed from
			 * the state the firing leaves and given to the selector. Each place
			 * that updates a propensity in that span asks
			 * holdFiringPropensityUpdate() first: an observable whose count
			 * changes, a molecule the transformation deletes, and a product
			 * molecule's reactions (MoleculeType::updateRxnMembership, and
			 * updateConnectedRxnMembership under -connect).
			 *
			 * A reaction whose rate reads no observable is updated as before, and
			 * a system with no reaction that reads one has no such span.
			 *
			 * Setup and resetConcentrations use the same hold, and end it with
			 * dropDeferredFiringPropensityUpdates() (issue #162). */
			void noteObservableDependentReaction() { hasObservableDependentReactions = true; }
			void beginDeferredFiringPropensityUpdates();
			bool holdFiringPropensityUpdate(ReactionClass *r) {
				return deferringFiringPropensityUpdates
						&& noteHeldFiringPropensityUpdate(r);
			}
			void endDeferredFiringPropensityUpdates();
			/* Setup counts the seed molecules into the observables one at a
			 * time (MoleculeType::prepareForSimulation), and resetConcentrations
			 * takes every molecule out of them one at a time before setup
			 * counts the saved ones back (SystemSnapshot::restore). Those
			 * counts are of no state the system is in either: kb*(A - thr) is
			 * negative at A = 1, and a model that starts at A = 100 with
			 * thr = 50 was refused at setup (issue #162). Both hold the same
			 * updates, and end the hold here, without computing what it held.
			 * Each held reaction keeps a stale propensity, and so does the
			 * selector, until setup's recompute_A_tot() computes every rate
			 * from the counted state; a restore reaches it through the setup
			 * that follows. So this is safe only where a full recompute, or a
			 * new selector, comes before the next reaction is selected. */
			void dropDeferredFiringPropensityUpdates();

			/* Complex topology generation counter: incremented whenever complexes
			 * merge or split, invalidating cached distinct-complex counts (#156)
			 * and triggering propensity updates for pure-context per-complex rules
			 * after distant splits/joins (#116 part 1). */
			uint64_t getComplexTopologyGeneration() const { return complexTopologyGeneration; }
			void notifyComplexTopologyChanged() { ++complexTopologyGeneration; }
			void updateComplexCountDependentReactions();

			/* The molecule types a complex-scoped local function counts (each
			 * has such a function among its type-II functions). A firing that
			 * can join or split complexes refreshes their functions on its
			 * product complexes; see ReactionClass::fire(). Set in
			 * prepareForSimulation(). */
			const vector<MoleculeType *> &getComplexScopedTypeIIMoleculeTypes() const {
				return complexScopedTypeIIMoleculeTypes;
			}
			/* Whether members holds a molecule that carries the value of a
			 * complex-scoped local function (a type-I molecule of one). On a
			 * complex that holds none, evaluating such a function sets nothing. */
			bool holdsComplexScopedFunctionCarrier(const list<Molecule *> &members) const;




			void evaluateAllLocalFunctions();
			/* Mark cached local-function values stale after a system observable
			 * they read has changed; the refresh is deferred to the end of the
			 * current reaction firing (ruleworld/nfsim#104). */
			void markGlobalLocalFunctionsDirty() {
				if (hasGlobalDependentLocalFunctions) globalLocalFunctionsDirty = true;
			}
			void refreshDirtyGlobalLocalFunctions();
			/* bngsim: a local function marked after it was added
			 * (LocalFunction::markDependsOnGlobalObservable). */
			void noteGlobalDependentLocalFunction() { hasGlobalDependentLocalFunctions = true; }
			/* bngsim: a count some function reads changed
			 * (Observable::updateDependentReactions). A value a local function
			 * took before the change, since the last refresh, was taken at a
			 * count that is no longer current, even where the count ends where
			 * the refresh saw it (an edit that adds molecules and removes as
			 * many), so the refresh has to walk. */
			void noteFunctionReadCountChanged() {
				if (!hasGlobalDependentLocalFunctions) return;
				globalLocalFunctionsDirty = true;
				if (globalLocalFunctionEvaluatedSinceRefresh) globalLocalFunctionsMustWalk = true;
			}
			/* bngsim: a value was taken that reads a count outside a local
			 * function's argument: a local function's (LocalFunction::evaluateOn,
			 * and getValue at molecule scope), or a rate a composite computes
			 * from such a function and a global one that reads a count
			 * (CompositeFunction::evaluateOn). A firing takes rates before it
			 * puts a fixed species back at its count, so such a rate can be
			 * one off a count the refresh then finds unchanged. */
			void noteGlobalLocalFunctionEvaluated() { globalLocalFunctionEvaluatedSinceRefresh = true; }
			/* bngsim: forget the counts the refresh compares against. Setup has
			 * just evaluated every local function, and a snapshot restore,
			 * which calls it, recounts observables without noting a change, so
			 * the next refresh walks and takes the counts again. */
			/* A rule whose local functions gave a reactant a negative rate
			 * factor (DORRxnClass::evaluateLocalFunctions). It is refused only
			 * if the value is still negative once the counts are settled: at
			 * the end of a refresh of the local functions, which ends each
			 * firing and begins each step, and at the end of setup. */
			void notePendingNegativeRateFactor(ReactionClass *r) { pendingNegativeRateRxns.push_back(r); }
			void refusePendingNegativeRateFactors();
			void resetGlobalLocalFunctionRefresh() {
				refreshReadObservables.clear();
				refreshReadCounts.clear();
				refreshCountsTaken = false;
				globalLocalFunctionsDirty = false;
				globalLocalFunctionsMustWalk = false;
				globalLocalFunctionEvaluatedSinceRefresh = false;
			}


			void addObservableForOutput(Observable *o);

			void addOutputter(Outputter *op);
			void dumpOutputters();


			/* functions needed while running the simulation */
			// NETGEN
			//Complex * getComplex(int ID_complex) const { return allComplexes.at(ID_complex); };
			//Complex * getNextAvailableComplex();
			//void notifyThatComplexIsAvailable(int ID_complex);

			double sim(double time, long int sampleTimes);

			/* run the simulation for a given length of time, output all results to the registered
			 * file.  The number of sample times is the number of times the function will output to
			 * a file divided equally throughout the elapsed time  */
			double sim(double time, long int sampleTimes, bool verbose);

			/* run the simulation up until the stopping time (but not exceding the stopping time. This
			 * will not output anything to file (so must be done manually) and returns the current time
			 * of the simulation, which will always be less than the stopping time */
			double stepTo(double stoppingTime);

			void singleStep();

			/* runs the simulation without output for the given duration.  After, the clock is reset to
			 * the absolute start time, so it is as if no time has elapsed */
			void equilibrate(double duration);
			void equilibrate(double duration, int statusReports);

			/* replenishes the system counts of fixed species molecules */
			void replenishFixedSpecies();
			bool replenishFixedSpeciesInFiring();


			//For moleculeTypes to do a quick lookup and see where a particular reaction
			//is mapped to.  This is an optimization....
			void registerRxnIndex(int rxnId, int rxnPos, int rxnIndex) {rxnIndexMap[rxnId][rxnPos]=rxnIndex;};
			int getRxnIndex(int rxnId, int rxnPos) const { return rxnIndexMap[rxnId][rxnPos]; };

			void turnOff_OnTheFlyObs();
			void turnOnOutputEventCounter() { outputEventCounter=true; };
			int getGlobalEventCounter() { return globalEventCounter; };

			void addParameter(const string& name,double value);
			double getParameter(const string& name);
			double* getParameterPtr(const string& name);
			const map<string, double>& getParameterMap() const { return paramMap; }
			void setParameter(const string& name, double value);
			bool setCompartmentSizeParameter(const string& compartmentId, const string& parameterName);

			// Parameters that may be changed after load. A rule whose rate is
			// zero at load is kept only if its rate is read from one of these;
			// any other such rule is left out, and recorded so that a later
			// setParameter of its rate can say that it has no effect.
			void setChangeableParameters(const set<string>& names) { changeableParameters = names; }
			bool isChangeableParameter(const string& name) const { return changeableParameters.count(name) > 0; }
			void addRuleLeftOutAtZeroRate(const string& parameterName, const string& ruleName);
			void updateCompartmentSizesFromParameters();
			void updateSystemWithNewParameters();
			void printAllParameters();

			// RNG management for thread-safe, deterministic simulations
			void seedRNG(unsigned long seed) { rng_.seed(seed); }
			NfsimRNG& getRNG() { return rng_; }

			// Opt-in instrumentation for profiling irregular reaction work.
			void enableProfiling(const string &outputPath) { profiler.enable(outputPath); }
			bool isProfilingEnabled() const { return profiler.isEnabled(); }
			void resetProfiling() { profiler.reset(); }
			void recordProfilePhase(const string &phase, clock_t elapsed) {
				profiler.recordPhase(phase, elapsed);
			}
			void beginProfileReactionFire(int rxnId, const string &rxnName) {
				profiler.beginReactionFire(rxnId, rxnName);
			}
			void recordProfileReactionFire(int rxnId, const string &rxnName,
					clock_t elapsed, bool nullEvent) {
				profiler.recordReactionFire(rxnId, rxnName, elapsed, nullEvent);
			}
			void recordProfileMatchCandidate() {
				profiler.recordMatchCandidate();
			}
			void recordProfileMembershipUpdate() {
				profiler.recordMembershipUpdate();
			}
			void recordProfileMembershipPhase(double elapsed) {
				profiler.recordMembershipPhase(elapsed);
			}
			bool isProfileReactionActive() const {
				return profiler.isReactionActive();
			}
			void beginProfileTemplateCompare() {
				profiler.beginTemplateCompare();
			}
			void endProfileTemplateCompare() {
				profiler.endTemplateCompare();
			}
			void recordProfileConnectivity(double elapsed,
					unsigned long long moleculesVisited,
					unsigned long long edgeVisits) {
				profiler.recordConnectivity(elapsed, moleculesVisited, edgeVisits,
						profiler.getConnectivityContext());
			}
			void recordProfileConnectivity(double elapsed,
					unsigned long long moleculesVisited,
					unsigned long long edgeVisits,
					unsigned long long minimumMoleculeId,
					unsigned long long maximumMoleculeId,
					unsigned long long componentSignature) {
				profiler.recordConnectivity(elapsed, moleculesVisited, edgeVisits,
						profiler.getConnectivityContext(), minimumMoleculeId,
						maximumMoleculeId, componentSignature);
			}
			ProfileConnectivityContext beginProfileConnectivityContext(
					ProfileConnectivityContext context) {
				return profiler.beginConnectivityContext(context);
			}
			void endProfileConnectivityContext(
					ProfileConnectivityContext previous) {
				profiler.endConnectivityContext(previous);
			}
			ProfileConnectivityContext getProfileConnectivityContext() const {
				return profiler.getConnectivityContext();
			}
			void recordProfileTopologyMutation() {
				profiler.recordTopologyMutation();
			}
			void recordProfileLocalFunctionComponentCandidate(
					bool alreadyCovered) {
				profiler.recordLocalFunctionComponentCandidate(alreadyCovered);
			}
			void recordProfileBind(double elapsed) {
				profiler.recordBind(elapsed);
			}
			void recordProfileUnbind(double elapsed) {
				profiler.recordUnbind(elapsed);
			}
			void recordProfileComplexMaintenance(double elapsed,
					unsigned long long moleculesTouched) {
				profiler.recordComplexMaintenance(elapsed, moleculesTouched);
			}
			void recordProfileAffectedComplexes(unsigned long long complexes,
					unsigned long long molecules) {
				profiler.recordAffectedComplexes(complexes, molecules);
			}
			void recordProfileCanonicalLabel(double elapsed,
					unsigned long long nodes,
					unsigned long long edges,
					bool nautyCalled) {
				profiler.recordCanonicalLabel(elapsed, nodes, edges, nautyCalled);
			}
			void recordProfileMappingPush() {
				profiler.recordMappingPush();
			}
			void recordProfileMappingPop() {
				profiler.recordMappingPop();
			}
			void recordProfileMappingRemove() {
				profiler.recordMappingRemove();
			}
			void recordProfileMappingConfirm() {
				profiler.recordMappingConfirm();
			}
			void recordProfileReactantListExpansion(unsigned long long expandedSlots,
					double elapsed) {
				profiler.recordReactantListExpansion(expandedSlots, elapsed);
			}
			void recordProfileReactantTreeExpansion(unsigned long long expandedSlots,
					double elapsed) {
				profiler.recordReactantTreeExpansion(expandedSlots, elapsed);
			}
			void recordProfileTransformation(double elapsed) {
				profiler.recordTransformation(elapsed);
			}
			void recordProfileProductPreparation(double elapsed,
					unsigned long long moleculesPrepared) {
				profiler.recordProductPreparation(elapsed, moleculesPrepared);
			}
			void recordProfileProductCollection(double elapsed,
					unsigned long long moleculesAdded) {
				profiler.recordProductCollection(elapsed, moleculesAdded);
			}
			void recordProfileObservableRemoval(double elapsed,
					unsigned long long molecules) {
				profiler.recordObservableRemoval(elapsed, molecules);
			}
			void recordProfileObservableAddition(double elapsed,
					unsigned long long molecules) {
				profiler.recordObservableAddition(elapsed, molecules);
			}
			bool writeProfile() const { return profiler.write(); }

	        NFstream& getOutputFileStream();
	        NFstream& getReactionFileStream();
	        NFstream& getConnectedRxnFileStream();
	        NFstream& getConnectedRxnListFileStream();

	        // NETGEN -- method to access allComplexes
	        ComplexList & getAllComplexes( )  {  return allComplexes;  };

			/*! keeps track of null events (ie binding events that have
			    been rejected because molecules are on the same complex)
			 */
			static int NULL_EVENT_COUNTER;

			/*!
				turns on csv format, so that instead of a gdat file, a comma delimited
				file is generated.
			*/
			void turnOnCSVformat() { this->csvFormat = true; };
			/*
			 * turn tagged reaction flag on for output if any reactions are tagged
			 * Arvind Rasi Subramaniam
			 */
			void turnOnTagRxnOutput() { this->anyRxnTagged = true; };
			bool getAnyRxnTagged() { return anyRxnTagged; };

			/*
			 * track connected reactions after each reaction firing for
			 * debugging.
			 * Arvind Rasi Subramaniam Nov 21, 2018
			 */
			void setTrackConnected(bool value) { this->trackConnected = value; };
			bool getTrackConnected() { return this->trackConnected; };
			/*
			 * print connected reactions at the beginning of the simulation for
			 * checking that we represented our intuition correctly in the model.
			 * Arvind Rasi Subramaniam Nov 12, 2019
			 */
			void setPrintConnected(bool value) { this->printConnected = value; };
			bool getPrintConnected() { return this->printConnected; };

			/*
			 * Write reaction and molecule numbers instead of names to reduce file size
			 * This flag will also output two tsv files of list of molecules and reactions.
			 * Arvind Rasi Subramaniam Feb 18, 2019
			 */
			void setRxnNumberTrack(bool value) { this->trackRxnNumber = value; };
			bool getRxnNumberTrack() { return this->trackRxnNumber; };

			/* Turn on inference and use of connectivity
			 * Arvind Rasi Subramaniam
			 */
			void useConnectivityFlag(bool connectivityFlag) {this->connectivityFlag = connectivityFlag;};
			bool getConnectivityFlag() {return connectivityFlag;};

			void setMaxCpuTime(double time) { max_cpu_time = time; };

			clock_t start,finish;
			double current_cpu_time = 0;

			void setConnectedReactions(int rxn1, int rxn2) {connectedReactions[rxn1][rxn2] = true;};
			bool areReactionsConnected(int rxn1, int rxn2) {return connectedReactions[rxn1][rxn2];};

			/* Track the last reaction firing time
			 * This is done to make sure that the reaction runs to completion
			 * @author: Arvind R. Subramaniam
			 * @date: 13 Nov 2019
			 */
			void setLastRxnTime(double rxnTime) {this->lastRxnTime = rxnTime;};
			double getLastRxnTime() {return this->lastRxnTime;};

			/*
			 * print new data
			*/
			void setOutputMoleculeTypes(bool setVal) { this->outputMoleculeTypesFile = setVal; };
			void setOutputRxnFiringCounts(bool setVal) { this->outputRxnFiringCountsFile = setVal; };

			// AS2023 - buffer size setter/getter, in units of firings. This is 
			// here to allow the user to juggle the added burden of reaction logging
			// between memory vs CPU.
			int getLogBufferSize() { return this->log_buffer_size; };
			void setLogBufferSize(int bsize) { this->log_buffer_size = bsize; };

			// AS2023 - Species log helper functions
			void setSpeciesLog(string logstr) { this->speciesLog = logstr; };
			string getSpeciesLog() { return this->speciesLog; };
			
		protected:

			///////////////////////////////////////////////////////////////////////////
			// The invariant system properties, created when the system is created and before
			// the system is prepared
			string name;         /*!< arbitrary name of the system  */
			// NETGEN -- is this needed?
			bool useComplex;     /*!< sets whether or not to dynamically track complexes */
			bool useBinaryOutput; /*!< set to true to turn on binary output of data */
			bool evaluateComplexScopedLocalFunctions = true; /*!< set to true to turn on enable complex-scoped local functions */
			int universalTraversalLimit; /*!< sets depth to traverse molecules when updating reactant lists */
			bool onTheFlyObservables;    /*!< sets whether or not observables are calculated on the fly */
		    bool outputGlobalFunctionValues; /*< set to true to output the value of all global functions at each output step */
		    int globalMoleculeLimit; /*< total number of any particular molecule that can be created, default=100,000 */
		    bool outputEventCounter; /*< set to true to output the cumulative number of events at each output step */

			bool hasTimeDependentFunctions;
			set<string> timeReadingFunctions; /* functions whose expression reads time() */
			set<string> changeableParameters; /* parameters that may be changed after load */
			map<string, vector<string> > rulesLeftOutAtZeroRate; /* rate parameter -> rules left out at load */
			map<string, vector<string> > functionReferences; /* function -> functions it references */
			set<string> functionsReachedFrom(const string& name) const;
			struct TimeTable { vector<double> xs; bool linear; bool read; };
			map<string, TimeTable> timeTables; /* every table indexed by time, by function name */
			vector<double> timeBreakpoints; /* sorted, distinct: the breakpoints of the tables rate laws read */
			vector< pair<double,double> > linearTimeRamps; /* the first and last breakpoint of each linear one */
			double nextTimeBreakpoint(double t) const;
			double timeTablePanelCap(double t, double nextBreak) const;
			double timeTablePropensityAt(double t);
			double nextTimeTableFiring(double &hazardLeft, double tLim, double readEnd, double hmax);
			bool advanceTimeTables(double tStop);
		    bool anyRxnTagged; /*< sets whether any reaction is tagged for output when it fires */
		    bool connectivityFlag = false; /* Whether to infer and use reaction connectivity  for updating molecule rxn membership*/
		    bool trackConnected = false; /* Whether to track connected reactions after each reaction firing. Useful for debugging */
		    bool printConnected = false; /* Whether to print connected reactions at the beginning of the simulation. Useful for debugging */
			bool outputMoleculeTypesFile; /* Output molecule types (default: false) */
			bool outputRxnFiringCountsFile; /* Output reaction firing counts (default: false) */
		    bool trackRxnNumber = false; /* Whether to track reaction numbers instead of names for minimizing file size */
		    double lastRxnTime = 0.0; /* Time when the last reaction was fired */
			bool reactionTrackingEnabled = false; /* tells if reaction tracking is on, for rxnlog argument */

			double numberPerQuantityUnit;  // 0.0 means unset (no conversion)
			bool hasSpeciesCompartmentPatternsFlag;
			bool hasSurfaceCompartmentFlag;

		    int globalEventCounter;

			string speciesLog; /* AS2023 - log string for initial species */
			
			/* Compartments for cBNGL spatial models */
			map<string, Compartment*> compartments;  // Map of compartment ID to Compartment object
			mutable Compartment* defaultCompartment = nullptr;  // Default compartment for backwards compatibility

			EnergyFunction *energyFunction;  /* Holds eBNGL energy patterns and expansion parameters */

		    ///////////////////////////////////////////////////////////////////////////
			// The container objects that maintain the core system configuration
			vector <MoleculeType *> allMoleculeTypes;  /*!< container of all MoleculeTypes in the simulation */
			vector <ReactionClass *> allReactions;    /*!< container of all Reactions in the simulation */
			/* created by rasi to see if the reaction connectivity can be inferred at the beginning
			 * to avoid the time-intensive search during each simulation run.
			 */
			vector <TemplateMolecule *> allTemplateMolecules;    /*!< container of all Reactions in the simulation */
            // NETGEN
			//vector <Complex * > allComplexes;         /*!< container of all complexes in the simulation */
			//queue <int> nextAvailableComplex;         /*!< queue tells us which complexes can be used next */
			vector <Outputter *> allOutputters;    /*!< manages the outputters of the system */

			ComplexList  allComplexes;                /*!< a container to track all complexes in the system */

			vector <Observable *> obsToOutput; /*!< keeps ordered list of pointers to observables for output */
			vector <Observable *> speciesObservables;

			DumpSystem *ds;


			///////////////////////////////////////////////////////////////////////////
			// The container objects that maintain the functional expressions
			//vector <FunctionReference *> functionReferences;
			vector <GlobalFunction *> globalFunctions;    /*!< container of all global functions available to the system */
			vector <LocalFunction *> localFunctions;      /*!< container of all local functions available to the system */
			vector <MoleculeType *> complexScopedTypeIIMoleculeTypes; /*!< see getComplexScopedTypeIIMoleculeTypes() */
			vector <char> carriesComplexScopedFunction; /*!< by type ID; see holdsComplexScopedFunctionCarrier() */
			bool hasGlobalDependentLocalFunctions = false;
			bool globalLocalFunctionsDirty = false;
			/* bngsim: the counts local functions read (Observable::isReadByLocalFunction),
			 * as they were at the last refresh of the local functions, and
			 * whether a value was taken since then that a later change to one
			 * of them left behind (noteFunctionReadCountChanged). */
			vector <Observable *> refreshReadObservables;
			vector <int> refreshReadCounts;
			bool refreshCountsTaken = false;
			bool globalLocalFunctionEvaluatedSinceRefresh = false;
			bool globalLocalFunctionsMustWalk = false;
			vector <ReactionClass *> pendingNegativeRateRxns;
			vector <ReactionClass *> necessaryUpdateRxns; /*!< list of all  reactions that need to update propensity after each step*/

			vector <CompositeFunction *> compositeFunctions;


			///////////////////////////////////////////////////////////////////////////
			// Properties of the system that update in time
			double a_tot;        /*< the sum of all a's (propensities) of all reactions */
			double current_time; /*< keeps track of the simulation time */
			ReactionClass * nextReaction;  /*< keeps track of the next reaction to fire */
			bool pendingStepEventValid = false; /*< cached waiting-time draw for stepTo() */
			double pendingStepEventTime = 0.0; /*< absolute event time for cached stepTo() draw */
			double pendingStepHazard = 0.0; /*< where a linear time table ramps, the cached draw's hazard still to spend */
			double timeTablePanel = 0.0; /*< the last integration panel's length there; 0 starts at the cap */
			// max CPU time for simulation
			double max_cpu_time;

			///////////////////////////////////////////////////////////////////////////
			// protected functions needed only by the system while running a simulation
			double get_A_tot() const { return a_tot; };
			double recompute_A_tot();
			void checkFiniteAtot() const;
			double getNextRxn();
			double getMaxCpuTime() const { return max_cpu_time; };
			void invalidateStepToCache() {
				pendingStepEventValid = false;
				pendingStepEventTime = 0.0;
				pendingStepHazard = 0.0;
			}


			///////////////////////////////////////////////////////////////////////////
			// Neccessary variables and methods for outputting
			//ofstream outputFileStream; /* the stream to a file to write out the results */
			NFstream outputFileStream; /* NFstream is a smart stream that uses ofstream or stringstream depending on whether NF_MPI is defined */
			NFstream reactionOutputFileStream; /* NFstream is a smart stream that uses ofstream or stringstream depending on whether NF_MPI is defined */
			NFstream connectedRxnFileStream; /* NFstream is a smart stream that uses ofstream or stringstream depending on whether NF_MPI is defined */
			NFstream connectedRxnListFileStream; /* NFstream is a smart stream that uses ofstream or stringstream depending on whether NF_MPI is defined */
			NFstream moleculeTypeFileStream;
			NFstream rxnListFileStream;
			void outputGroupDataHeader();


			void outputAllPropensities(double time, int rxnFired);
			ofstream propensityDumpStream;

			bool csvFormat;


			///////////////////////////////////////////////////////////////////////////
			//random data structures and variables used for optimization....
			int **rxnIndexMap;


			map <string,double> paramMap;



			//Data structure that performs the selection of the next reaction class
			ReactionSelector * selector;
			struct DeferredCompactPartnerPoolUpdate {
				DeferredCompactPartnerPoolUpdate() :
						pool(0), oldPoolSize(0), newPoolSize(0) {}
				CompactPartnerPool *pool;
				int oldPoolSize;
				int newPoolSize;
			};
			bool deferringMembershipPropensityUpdates = false;
			bool deferringFiringPropensityUpdates = false;
			bool hasObservableDependentReactions = false;
			vector<ReactionClass *> heldFiringReactions;
			bool noteHeldFiringPropensityUpdate(ReactionClass *r);
			unsigned long long deferredFiringUpdateGeneration = 0;
			vector<ReactionClass *> deferredMembershipReactions;
			vector<DeferredCompactPartnerPoolUpdate>
					deferredCompactPartnerPoolUpdates;
			unsigned long long deferredMembershipUpdateGeneration = 0;
			uint64_t complexTopologyGeneration = 1;
			vector<ReactionClass *> complexCountDependentReactions;

			// To look up connected reactions quickly
			vector <vector <bool> > connectedReactions;

			// Per-instance random number generator for thread safety
			NfsimRNG rng_;

			NFsimProfile profiler;

			// AS2023 - sets the default log buffer size to 10000 firings.
			int log_buffer_size = 10000;

			SystemSnapshot *savedSnapshot;

		private:
			list <Molecule *> molList;
			list <Molecule *>::iterator molListIter;

			///////////////////////////////////////////////////////////////////////////
			//Iterators that allow fast traversal of the object containers

			vector<Observable *>::iterator obsIter;
			vector<MoleculeType *>::iterator molTypeIter;  /* to iterate over allMoleculeType */
			vector <ReactionClass *>::iterator rxnIter;    /* to iterate over allReactions */
			// NETGEN -- moved to ComplexList class
			//vector <Complex *>::iterator complexIter;      /* to iterate over allComplexes */
			vector <GlobalFunction *>::iterator functionIter; /* to iterate over Global Functions */
	};

	class ProfileConnectivityScope
	{
		System *system;
		ProfileConnectivityContext previous;
		bool enabled;

	public:
		ProfileConnectivityScope(System *s, ProfileConnectivityContext context)
			: system(s), previous(PROFILE_CONNECTIVITY_OTHER), enabled(false) {
			enabled = system != 0 && system->isProfileReactionActive();
			if (enabled)
				previous = system->beginProfileConnectivityContext(context);
		}
		~ProfileConnectivityScope() {
			if (enabled)
				system->endProfileConnectivityContext(previous);
		}
	};

	//!  Keeps track of the types of molecules that can exist.
	/*!
      This class maintains information about a "type" of molecule in the System.
	  It keeps track of all reactions that this "type" of molecule can possibly
	  be a part of and a list of the default binding sites and states.  It also
	  keeps track and updates all Observables that pertain to this MoleculeType.
	  And perhaps most importantly, it keeps track of all Molecules that exist in
	  the simulation of this molecule "type."  It has functions which allow it
	  also to populate itself with a number of default molecules, making initializations
	  of the simulation easier.
	    @author Michael Sneddon
	 */
	class MoleculeType
	{
		public:

			MoleculeType(
					string name,
					vector <string> &compName,
					System *s);

			MoleculeType(
					string name,
					vector <string> &compName,
					vector <string> &defaultCompState,
					System *s);

			MoleculeType(
					string name,
					vector <string> &compName,
					vector <string> &defaultCompState,
					vector < vector<string> > &possibleCompStates,
					System *system);

			MoleculeType(
					string name,
					vector <string> &compName,
					vector <string> &defaultCompState,
					vector < vector<string> > &possibleCompStates,
					vector <bool> isIntegerComponent,
					System *system);

			MoleculeType(
					string name,
					vector <string> &compName,
					vector <string> &defaultCompState,
					vector < vector<string> > &possibleCompStates,
					vector <bool> isIntegerComponent,
					bool pop_type,
					System *system);

			~MoleculeType();

			string getName() const { return name; };
			int getTypeID() const { return type_id; };
			System * getSystem() const { return system; };

			/*! bngsim: the complex-topology generation of the last merge that
			    moved a molecule of this type into another complex.  A list whose
			    matches were each in a complex of their own stays so until such a
			    merge (see ReactantList::mayShareComplexes()). */
			void noteMergedAt(uint64_t topoGen) { lastMergeTopologyGen = topoGen; }
			uint64_t getLastMergeTopologyGeneration() const { return lastMergeTopologyGen; }

			//Function to access component information
			int getNumOfComponents() const { return numOfComponents; };
			const string& getComponentName(int cIndex) const;
			void getPossibleComponentStates(int cIndex, list <string> &nameList);
			int getDefaultComponentState(int cIndex) const { return defaultCompState[cIndex]; };
			// AS2023 - we need the comp states in a vector
			vector < vector < string > > getPossibleCompStates() {return possibleCompStates;};

			int getCompIndexFromName(const string& cName) const;
			string getComponentStateName(int cIndex, int cValue);
			int getStateValueFromName(int cIndex, string stateName) const;




			// set of functions that deal with equivalent (aka symmetric) components
		    // Here is how this works:
			// Every set of sites with an equivalent name is termed an "equivalency class".  For instance,
			// given a molecule such as: L(r,r,r,t,t), there are two equivalency classes, one for site 'r'
			// and one for site 't'.  Internally to NFsim, the sites are relabeled 'r1','r2','r3', etc.
			//
			//
			int getNumOfEquivalencyClasses() const { return this->n_eqComp; };
			// returns a string array with length numberOfEquivalencyClasses giving the generic component names
			string *getEquivalencyClassCompNames() const { return this->eqCompOriginalName; };
			void addEquivalentComponents(vector <vector <string> > &identicalComponents);
			bool isEquivalentComponent(const string& cName) const;
			bool isEquivalentComponent(int cIndex) const;
			void getEquivalencyClass(int *&components, int &n_components, const string& cName) const;

			// given a generic component name or specific component index, return the equivalence class number
			int getEquivalencyClassNumber(const string& cName) const;
			int getEquivalenceClassNumber(int cIndex) const;

			// given a component index, return the generic component name
			string getEquivalenceClassComponentNameFromComponentIndex(int cIndex) const;





			// query or set population type
			bool isPopulationType() const { return population_type; };

			bool isIntegerComponent(const string& cName) const;
			bool isIntegerComponent(int cIndex) const;

			//functions that handle the observables
			int getNumOfMolObs() const { return (int)molObs.size(); };
			string getMolObsName(int obsIndex) const;
			MoleculesObservable * getMolObs(int obsIndex) const { return molObs.at(obsIndex); };
			int getMolObsCount(int obsIndex) const;
			void removeFromObservables(Molecule * m);
			void addToObservables(Molecule * m);
			void outputMolObsNames(NFstream &fout);
			void outputMolObsCounts(NFstream &fout);
			void printMolObsNames();
			void printMolObsCounts();



			void addAllToObservables();


			//function to access particular molecules or reactions (these are really only
			//used when debugging or running the walker...
			Molecule * getMolecule(int ID_molecule) const;
			int getMoleculeCount() const;

			int getReactionCount() const { return reactions.size(); };
			/* Mapping storage is dense only over reaction registrations that can
			 * actually attach a MappingSet to a molecule.  Compact EnergyPattern
			 * partner-side registrations use a shared pool instead. */
			int getReactionMappingIndex(int reactionIndex) const {
				return reactionMappingIndices[reactionIndex];
			};
			int getReactionMappingCount() const {
				return reactionMappingCount;
			};
			bool canSkipIndirectMembership(ReactionClass *firedReaction) const;
			int getRxnIndex(ReactionClass * rxn, int rxnPosition);
			CompactPartnerPool *getOrCreateCompactPartnerPool(int componentIndex);



			//Functions to generate molecules, remove molecules at the beginning
			//or during a running simulation
			Molecule *genDefaultMolecule(Compartment *c = 0);

			void removeAllMolecules();

			void addMoleculeToRunningSystem(Molecule *&mol);
			void addMoleculeToRunningSystemButDontUpdate(Molecule *&mol);
			void removeMoleculeFromRunningSystem(Molecule *&m);
			void removeMoleculeFromRunningSystemButDontUpdate(Molecule *&m);
			void removeFromRxns(Molecule * m);



			//Adds the basic components that this MoleculeType needs to reference
			void addReactionClass(ReactionClass * r, int rPosition);
			void addMolObs(MoleculesObservable * mo) { molObs.push_back(mo); }; //could add check here to make sure observable is of this type
			int createComplex(Molecule *m) { return (system->getAllComplexes()).createComplex(m); };
			void addTemplateMolecule(TemplateMolecule *t);

			/* handle DOR reactions */
			//void addDORrxnClass(ReactionClass * r, int rPosition);
			//int getDORrxnCount() const { return indexOfDORrxns.size(); };
			//ReactionClass * getDORrxn(int index) const { return reactions.at(indexOfDORrxns.at(index)); };
			//int getDORreactantPosition(int index) const { return reactionPositions.at(indexOfDORrxns.at(index)); };
			//int getDORreactantIndex(int index) const { return indexOfDORrxns.at(index); };


			/* updates a molecules membership (assumes molecule is of type this) */
			void updateRxnMembership(Molecule * m,
					ReactionClass * firedReaction = 0,
					bool directProduct = false);
			/* Updates only molecule membership in connected reactions.
			 * The connected reactions are inferred at the simulation start.
			 * Arvind Rasi Subramaniam
			 */
			void updateConnectedRxnMembership(Molecule * m, ReactionClass * r,
					bool directProduct = false);

			/* auto populate with default molecules */
			void populateWithDefaultMolecules(int moleculeCount);

			/* this method assumes all molecules in the simulation
			 * have been defined, and all reaction classes and observables
			 * have been added.  Then, this function will add those
			 * molecules to rxn lists and instantiate the counts of the observables.
			 * In general, you do not need to worry about this function because
			 * it automatically gets called by the System when you prepare the System*/
			void prepareForSimulation();


			//Debugging function that prints some useful information about this MoleculeType
			void printDetails() const;
			void printAllMolecules();


			//Functionality for local functions

			/* Type I local functions are functions that this molecule type needs to have
			 * always updated because it can react in a DOR reaction which needs the specified
			 * function.  DOR reactions identify these MoleculeTypes and add their function to
			 * the list of Type I functions for this MoleculeType.
			 *
			 * Type II local functions are those that require this MoleculeType as an observable
			 * or counter to be evaluated.  When this molecule gets updated, it has to automatically
			 * update all of its type II local functions.
			 *
			 * These functions return the index in the array indicating where these functions were
			 * added.  This allows local functions to quickly update molecules that need the local
			 * function information.
			 */
			int addLocalFunc_TypeI(LocalFunction *lf);
			int addLocalFunc_TypeII(LocalFunction *lf);
			vector <LocalFunction *> locFuncs_typeI;
			vector <LocalFunction *> locFuncs_typeII;

			int getNumOfTypeIFunctions() const {return locFuncs_typeI.size(); };
			LocalFunction *getTypeILocalFunction(int index) { return locFuncs_typeI.at(index); };
			int getNumOfTypeIIFunctions() const {return locFuncs_typeII.size(); };
			LocalFunction *getTypeIILocalFunction(int index) { return locFuncs_typeII.at(index); };

			int getNumOfDORrxns() const { return indexOfDORrxns.size(); };
			ReactionClass * getDORrxn(int dorRxnIndex) const { return reactions.at(indexOfDORrxns.at(dorRxnIndex)); };
			int getDORrxnIndex(int dorRxnIndex) const { return indexOfDORrxns.at(dorRxnIndex); };
			int getDORrxnPosition(int dorRxnIndex) const { return reactionPositions.at(indexOfDORrxns.at(dorRxnIndex)); };

			void setUpLocalFunctionListForMolecules();

			//Fixed Species methods
			// A fixed ($) species is held as the species it is (free molecules
			// of this type in its compartment and component states), matching
			// BioNetGen/bng3 semantics. A type may hold several fixed species.
			struct FixedSpecies {
				// State for each component; within an equivalency class the
				// states are sorted in the class's component order.
				vector <int> states;
				int count;
				Compartment *compartment;
			};
			void addFixedSpecies(const vector <int> &states, int count, Compartment *comp = nullptr);
			bool isFixed() const { return !fixedSpecies_.empty(); }
			const vector <FixedSpecies> &getFixedSpecies() const { return fixedSpecies_; }
			// True when mol is alive, unbonded, in f's compartment (if named),
			// and in f's states (comparing each equivalency class as a multiset).
			bool isOfFixedSpecies(Molecule *mol, const FixedSpecies &f) const;

		protected:

			void init(
				string name,
				vector <string> &compName,
				vector <string> &defaultCompState,
				vector < vector<string> > &possibleCompStates,
				vector <bool> isIntegerComponent,
				System *system);


			//basic info
			System *system;
			string name;
			int type_id;
			uint64_t lastMergeTopologyGen = 0;  // bngsim, see noteMergedAt()

			//keeps track of the key information about a MoleculeType - the component
			int numOfComponents;
			string *compName;
			std::unordered_map<string, int> compNameMap;
			vector < vector < string > > possibleCompStates;
			int *defaultCompState;
			bool *isIntegerCompState;
			const bool population_type;

			vector <FixedSpecies> fixedSpecies_;
			mutable vector <int> fixedClassStates_;  // scratch for isOfFixedSpecies()

			//set of variables to keep track of equivalent (aka symmetric) components
			int n_eqComp;
			string *eqCompOriginalName;
			int * eqCompSizes;
			string **eqCompName;
			int **eqCompIndex;

			// O(1) lookup: maps a component index to its equivalence class index
			int *indexToEqClass;


			//Lists and vectors of everything we need to know
			MoleculeList * mList;

			vector <ReactionClass *> reactions; /* List of reactions that this type can be involved with */
			vector <int> reactionPositions;   /* the position in the reaction for this type of molecule */
			/* For each fired reaction (by rxnId), the indices into 'reactions' of the
			 * entries connected to it, in native order. Built on first use by
			 * updateConnectedRxnMembership so that -connect visits only connected
			 * reactions while keeping the order of a full membership refresh. */
			vector < vector <int> > connectedReactionIndices;
			vector <char> connectedReactionIndicesBuilt;
			unsigned int connectedReactionIndicesSize = 0;
			vector <int> reactionMappingIndices;
			int reactionMappingCount;
			vector <CompactPartnerPool *> compactPartnerPools;

			vector <int> indexOfDORrxns;


			vector <MoleculesObservable *> molObs;  /* list of things to keep track of */

			vector <TemplateMolecule *> allTemplates; /* keep track of all templates that exist of this type
															so that they are easy to delete from memory at the end */

			ReactionClass *rxn; /*used so we don't need to redeclare this at every call to updateRxnMembership */

			/* Cached direct-product membership decisions for compact EnergyPattern
			 * updates.  Dense decisions use one byte per reaction; sparse decisions
			 * use an ordered index list so the refresh loop skips unaffected rules. */
			struct DirectMembershipDecisionCacheEntry {
				DirectMembershipDecisionCacheEntry() : useReactionIndices(false) {}
				std::vector<unsigned char> decisions;
				std::vector<unsigned int> reactionIndices;
				bool useReactionIndices;
			};
			std::unordered_map<ReactionClass *, DirectMembershipDecisionCacheEntry>
				directMembershipDecisionCache;
			/* Cache the conservative type-invariance check as well.  A false entry
			 * keeps generic reaction lists on the existing per-molecule path. */
			std::unordered_map<ReactionClass *, bool>
				directMembershipDecisionCacheSafe;
			/* Static candidate index for weighted simple EnergyPattern reactions.
			 * Each bitset is ordered by reaction index, so iterating set bits keeps
			 * the native reaction order without scanning every registered reaction. */
			vector<vector<std::uint64_t> > compactEnergyCenterCandidateBits;
			vector<vector<std::uint64_t> > compactEnergyContextCandidateBits;
			vector<vector<std::uint64_t> > compactPartnerCandidateBits;
			vector<vector<unsigned int> > compactPartnerReactionIndices;
			vector<unsigned int> compactEnergyContextMinimumRequiredBits;
			vector<std::uint64_t> nonCompactMembershipCandidateBits;
			bool hasCompactEnergyMembershipIndex;



		private:
			//Some iterators so we don't have to instantiate a new iterator every time
			vector<Molecule *>::iterator molIter;  /* to iterate over mInstances */
			vector<MoleculesObservable *>::iterator molObsIter; /* to iterate over observables */
			vector <ReactionClass *>::iterator rxnIter; /* to iterate over reactions */
	};



	//!  Each molecule in the system is represented by an instance of this.
	/*!
      The base unit of the NFsim program, this class maintains instances of
	  individual objects that exist in the simulation.  Molecules are able
	  to interact with their MoleculeType so that they also 'know' about the
	  reactions and observables they need to keep updated as they react and change
	  states.  There are also two static functions which are used to create
	  and delete bonds (bind and unbind).
	    @author Michael Sneddon
	 */
	class Molecule
	{
		public:

			/* constructors / deconstuctors */
			Molecule(MoleculeType * parentMoleculeType, int listId, Compartment * compartment);
			struct ShadowTag {};
			Molecule(ShadowTag, MoleculeType * parentMoleculeType, Compartment * compartment);
			~Molecule();

			static void bindShadow(Molecule *m1, int cIndex1, Molecule *m2, int cIndex2);
			static void unbindShadow(Molecule *m1, int cIndex);
			void setShadowComponentState(int cIndex, int stateValue) {
				if (cIndex >= 0 && cIndex < numOfComponents) component[cIndex] = stateValue;
			}
			void setShadowCompartment(Compartment *comp) { compartment = comp; }

			/* basic get functions for name, type, complex, and IDs*/
			int getMolListId() const { return listId; };
			string getMoleculeTypeName() const { return parentMoleculeType->getName(); };
			MoleculeType * getMoleculeType() const { return parentMoleculeType; };
			int getUniqueID() const { return ID_unique; };
			bool isAlive() const { return isAliveInSim; };
			void setAlive(bool isAlive) { isAliveInSim = isAlive; };

			void setComplexID(int currentComplex) { this->ID_complex=currentComplex; }

			int getComplexID() const { return ID_complex; };
			Complex * getComplex() const { return (parentMoleculeType->getSystem()->getAllComplexes()).getComplex(ID_complex); };
			int getDegree();

			// get (non-unqiue) label for this molecule (cIndex==-1) or one of it's components (cIndex>=0)
			string getLabel(int cIndex) const;
			
			/* Compartment accessors for cBNGL */
			Compartment* getCompartment() const { return compartment; }
			Compartment* getSpeciesCompartment() const;
			void setCompartment(Compartment* comp);
			string getCompartmentId() const;

			////////////////////////////////////////////////////////////////////////
			bool isPopulationType() const { return parentMoleculeType->isPopulationType(); } ;
			bool setPopulation( int count );
			int  getPopulation() const;
			bool incrementPopulation();
			bool decrementPopulation();

			// Not sure why these functions were not there, but I made the visitation variables protected
			// I left the remaining public for now
			// Arvind Rasi Subramaniam
			bool getVisitedMolecule() const { return hasVisitedMolecule; }
			void setVisitedMolecule(bool visit) { hasVisitedMolecule = visit; }
			bool * hasVisitedBond;
			TemplateMolecule *isMatchedTo;

			/* used when reevaluating local functions */
			bool hasEvaluatedMolecule;

			///////////////////////////////////////////////////////////////////////
			int getComponentState(int cIndex) const { return component[cIndex]; };
			int getComponentIndexOfBond(int cIndex) const { return indexOfBond[cIndex]; };
			std::uint64_t getBoundComponentMask() const { return boundComponentMask; };
			void setComponentState(int cIndex, int newValue);
			void setComponentState(string cName, int newValue);

			///////////// local function methods...
			void setLocalFunctionValue(double newValue,int localFunctionIndex);
			double getLocalFunctionValue(int localFunctionIndex);
			LocalFunction * getLocalFunction(int localFunctionIndex);
			void setUpLocalFunctionList();


			////////////////////////////////////////////////////////////////////

			/* accessor functions for checking binding sites */
			bool isBindingSiteOpen(int bIndex) const;
			bool isBindingSiteBonded(int bIndex) const;
			Molecule * getBondedMolecule(int bSiteIndex) const;
			int getBondedMoleculeBindingSiteIndex(int cIndex) const;

			int getRxnListMappingId(int rxnIndex) { 
				//return rxnListMappingId[rxnIndex];
				int mappingIndex = parentMoleculeType->getReactionMappingIndex(
						rxnIndex);
				if (mappingIndex < 0) return -1;
				MappingIdSet &mappingIds = rxnListMappingId2[mappingIndex];
				return (mappingIds.size() > 0) ?
					*mappingIds.begin() : -1;  //JJT: changing to handle multiple mappings per reaction
			};

			const MappingIdSet& getRxnListMappingSet(int rxnIndex) const {
				int mappingIndex = parentMoleculeType->getReactionMappingIndex(
						rxnIndex);
				if (mappingIndex < 0) {
					static const MappingIdSet emptyMappingSet;
					return emptyMappingSet;
				}
				return rxnListMappingId2[mappingIndex];
			}

			bool setRxnListMappingId(int rxnIndex, int rxnListMappingId) {
				int mappingIndex = parentMoleculeType->getReactionMappingIndex(
						rxnIndex);
				if (mappingIndex < 0) return rxnListMappingId == -1;
				if(rxnListMappingId == -1){
						this->rxnListMappingId2[mappingIndex].clear();
						//this->rxnListMappingId3[rxnIndex].clear();
						return true;
					}
					else{
						pair<MappingIdSet::iterator,bool> it =
							this->rxnListMappingId2[mappingIndex].insert(rxnListMappingId); //JJT: using a set* instead of int* to deal with multiple mappings per reaction
						return it.second; //JJT:  return whether it is a new insert or not
					}
			};



			void deleteRxnListMappingId(int rxnIndex, int rxnListMappingId){
				int mappingIndex = parentMoleculeType->getReactionMappingIndex(
						rxnIndex);
				if (mappingIndex >= 0)
					rxnListMappingId2[mappingIndex].erase(rxnListMappingId);
			}

			/* set functions for states, bonds, and complexes */
			//void setState(const char * stateName, int value);
			//void setState(int stateIndex, int value);
			void setBondTo(Molecule * m2, int bindingSiteIndex);
			void moveToNewComplex(int newComplexID) { ID_complex = newComplexID; };


			/* static functions which bind and unbind two molecules */
			static void bind(Molecule *m1, int cIndex1, Molecule *m2, int cIndex2);
			static void bind(Molecule *m1, string compName1, Molecule *m2, string compName2);
			// AS2023 - unbind now returns the indices of the molecule that's selected
			// for the unbinding for recording/logging purposesz
			static vector<int> unbind(Molecule *m1, int bSiteIndex);
			static vector<int> unbind(Molecule *m1, char * bSiteName);


			/* functions needed to traverse a complex and get all components
			 * which is important when we want to update reactions and complexes */
			/* returns true when a finite traversal limit excluded a bonded neighbor */
			bool traverseBondedNeighborhood(list <Molecule *> &members, int traversalLimit);
			// AS2023 - additional call sig to use with reaction firing logging
			void traverseBondedNeighborhood(list <Molecule *> &members, int traversalLimit, string &logstr);
			static bool breadthFirstSearch(list <Molecule *> &members, Molecule *m, int depth);
			// AS2023 - additional call sig to use with reaction firing logging
			static void breadthFirstSearch(list <Molecule *> &members, Molecule *m, int depth, string &logstr);
			void depthFirstSearch(list <Molecule *> &members);

			/* when we are ready to begin simulations, moleculeType calls this function
			 * so that this molecule can add itself to all the necessary lists */
			void prepareForSimulation();

			/* function that tells this molecule that it changed states or bonds
			 * and it should update its reaction membership */
			void updateRxnMembership(ReactionClass * r, bool useConnectivity,
					bool directProduct = false);
			void removeFromObservables();
			void addToObservables();

			/* DOR Functions*/
			// update local functions that may depend on this molecule,
			// i.e. this molecule's type appears in an observable that some local fcn references.
			// (this version only updateds lfcns on connected to this molecule) --Justin
			void updateTypeIIFunctions();
			// update local functions that may depend on this molecule,
			// i.e. this molecule's type appears in an observable that some local fcn references.
			// (this version updates lfcns on all product complexes) --Justin
			void updateTypeIIFunctions( vector <Complex *> & productComplexes );
			// update DOR reaction propensity that depends on this molecule (type I),
			// i.e. this molecule is an argument passed to a local function.
			void updateDORRxnValues();



			/* print functions for debugging */
			void printDetails();
			void printDetails(ostream &o);

			/* print bond details for debugging and tracking state changes */
			void printBondDetails();
			void printBondDetails(NFstream &o);
			void printBondDetails(ostream &o);
			static void printMoleculeList(list <Molecule *> &members);

			static int getUniqueIdCount() { return uniqueIdCount; };
			static const int NOT_IN_RXN = -1;


			int isObs(int oIndex) const { return isObservable[oIndex]; };
			void setIsObs(int oIndex, int isObs) { isObservable[oIndex]=isObs; };


			// /* used when reevaluating local functions */
			// bool hasEvaluatedMolecule;


			static const int NOSTATE = -1;
			static const int NOBOND = 0;
			static const int NOINDEX = -1;



		protected:
			/* used for traversing a molecule complex */
			bool hasVisitedMolecule;

			bool isPrepared;
			bool isAliveInSim;

			/* Set of IDs which identifies uniquely this molecule */
			int ID_complex;
			int ID_type;
			int ID_unique;
			int listId;

			static int uniqueIdCount;

			/* The type of this molecule */
			MoleculeType *parentMoleculeType;
			bool useComplex;
			
			/* Compartment for cBNGL spatial models */
			Compartment *compartment;

			/* track population properties */
			int population_count;

			/* store the states and bonds in arrays */


			///////////////////////////////////////////////////////////////////
			/* list of components */
			int *component;
			int numOfComponents;
			Molecule **bond;
			int *indexOfBond; /* gives the index of the component that is bonded to this molecule */
			std::uint64_t boundComponentMask;


			//////////// keep track of local function values
			double *localFunctionValues;


			//keep track of which observables I match (and how many times I match it)
			int *isObservable;


			//Used to keep track of which reactions this molecule is in...
			MappingIdSet* rxnListMappingId2;
			map<vector<Molecule *>, int>* rxnListMappingId3;
			int nReactions;

		private:
			template <bool PROFILE, bool TRACKING, bool TRACK_TRUNCATION>
			static bool breadthFirstSearchImpl(
					list <Molecule *> &members, Molecule *m, int depth,
					string *logstr, System *profileSystem);

			static queue <Molecule *> q;
			static queue <int> d;
			static list <Molecule *>::iterator molIter;

	};










	/* Simple compact EnergyPattern forward rules with the same partner
	 * molecule/component have identical partner-side eligibility.  Keep that
	 * eligibility once per molecule type instead of allocating one MappingSet
	 * and one pointer list per reaction.  MappingSets used by the reaction
	 * transformation itself remain per-reaction scratch objects. */
	class CompactPartnerPool {
		public:
			CompactPartnerPool() : molecules(), positions(),
					lastRefreshedMolecule(0), lastRefreshMatches(false),
					hasLastRefresh(false), registeredReactions(),
					compactPartnerPoolBatchable(true) {}

			int size() const { return static_cast<int>(molecules.size()); }
			void registerReaction(ReactionClass *reaction, bool batchable) {
				if (reaction == 0) return;
				registeredReactions.push_back(reaction);
				compactPartnerPoolBatchable =
						compactPartnerPoolBatchable && batchable;
			}
			const std::vector<ReactionClass *> &getRegisteredReactions() const {
				return registeredReactions;
			}
			bool supportsBatchUpdate() const {
				return !registeredReactions.empty() &&
						compactPartnerPoolBatchable;
			}
			Molecule *getByIndex(unsigned int index) const {
				return index < molecules.size() ? molecules[index] : 0;
			}
			bool contains(Molecule *molecule, unsigned int moleculeSlot) const {
				if (moleculeSlot >= positions.size()) return false;
				int position = positions[moleculeSlot];
				return position >= 0 &&
						static_cast<unsigned int>(position) < molecules.size() &&
						molecules[position] == molecule;
			}
			bool add(Molecule *molecule, unsigned int moleculeSlot) {
				invalidateRefreshCache();
				return addRaw(molecule, moleculeSlot);
			}
			bool remove(Molecule *molecule, unsigned int moleculeSlot) {
				invalidateRefreshCache();
				return removeRaw(molecule, moleculeSlot);
			}
			bool refresh(Molecule *molecule, unsigned int moleculeSlot,
					bool matches) {
				if (molecule == 0) return false;
				if (hasLastRefresh && lastRefreshedMolecule == molecule &&
						lastRefreshMatches == matches)
					return false;
				lastRefreshedMolecule = molecule;
				lastRefreshMatches = matches;
				hasLastRefresh = true;
				return matches ? addRaw(molecule, moleculeSlot)
						: removeRaw(molecule, moleculeSlot);
			}

		private:
			void invalidateRefreshCache() {
				hasLastRefresh = false;
				lastRefreshedMolecule = 0;
			}
			void ensurePositionCapacity(unsigned int moleculeSlot) {
				if (moleculeSlot >= positions.size())
					positions.resize(static_cast<size_t>(moleculeSlot) + 1, -1);
			}
			bool addRaw(Molecule *molecule, unsigned int moleculeSlot) {
				if (molecule == 0) return false;
				ensurePositionCapacity(moleculeSlot);
				int position = positions[moleculeSlot];
				if (position >= 0) return false;
				positions[moleculeSlot] = static_cast<int>(molecules.size());
				molecules.push_back(molecule);
				return true;
			}
			bool removeRaw(Molecule *molecule, unsigned int moleculeSlot) {
				if (moleculeSlot >= positions.size()) return false;
				int storedPosition = positions[moleculeSlot];
				if (storedPosition < 0 ||
						static_cast<unsigned int>(storedPosition) >= molecules.size() ||
						molecules[storedPosition] != molecule)
					return false;
				unsigned int position = static_cast<unsigned int>(storedPosition);
				unsigned int last = static_cast<unsigned int>(molecules.size() - 1);
				if (position != last) {
					Molecule *replacement = molecules[last];
					molecules[position] = replacement;
					positions[static_cast<unsigned int>(replacement->getMolListId())] =
							static_cast<int>(position);
				}
				molecules.pop_back();
				positions[moleculeSlot] = -1;
				return true;
			}
			std::vector<Molecule *> molecules;
			/* MoleculeList assigns a stable slot ID to every molecule object.  A
			 * dense reverse index avoids one unordered_map node and allocation per
			 * eligible partner while retaining O(1) membership updates. */
			std::vector<int> positions;
			Molecule *lastRefreshedMolecule;
			bool lastRefreshMatches;
			bool hasLastRefresh;
			std::vector<ReactionClass *> registeredReactions;
			bool compactPartnerPoolBatchable;
		};


	//!  Abstract Base Class that defines the interface for all reaction rules.
	/*!
	    A ReactionClass represents the set of reactions implied by a single reaction
	    rule along with the rate law and propensity of that reaction rule.  ReactionClasses
	    also store information needed to transform reactants.  A ReactionClass keeps a
	    reference to every reactant Molecule in the system that might participate in the
	    rule.  To determine if a particular set of connected Molecules is a possible reactant,
	    ReactionClasses use TemplateMolecules.  ReactionClasses come in several forms based
	    on how reactants are chosen and the rate law.  For typical ReactionClasses, each
	    reactant Molecule has an equal probability of reacting and therefore reactants
	    are selected to participate at random.  However, for ReactionClasses with rates
	    that depend functionally on local context, each reactant will have a different
	    probability and rate of reacting.  Such ReactionClasses have a distribution of rates
	    and so we refer to them as Distribution of Rates (DOR) Reactions.  DOR Reactions require
	    special handling because the participating reactants must be chosen based on its
	    weighted probability of reacting.  There are also reactionClasses that can support
	    functionally defined rate laws and michaelis-menton style reactions.  All of these
	    implementing classes are declared in the file reactions.hh.
	    @author Michael Sneddon
	*/
	class ReactionClass
	{
		// _NETGEN_
		friend class MatchSetIter;
		friend class Netgen;

		public:
			static const int NO_LIMIT = -3;

			static const int BASIC_RXN = 0;
			static const int DOR_RXN = 1;
			static const int OBS_DEPENDENT_RXN = 2;
			static const int DOR2_RXN = 4;



			ReactionClass(string name, double rate, string baseRateParameterName, TransformationSet *transformationSet, System *s);
			virtual ~ReactionClass();

			//! To get all reactant and product templates for inferring connectivity between reactions
			//! @author Arvind Rasi Subramaniam
			void setAllReactantAndProductTemplates(map <string,TemplateMolecule *> reactants,
					map <string,TemplateMolecule *> products);

			int getNumOfReactants() const { return n_reactants; };

			string getName() const { return name; };
			int getFireCounter() const { return fireCounter; };
			double getBaseRate() const { return baseRate; };
			string getBaseRateParameterName() const { return baseRateParameterName; };
			int getRxnType() const { return reactionType; };

			MoleculeType *getMoleculeTypeOfReactantTemplate(int pos) const;
			void setBaseRate(double newBaseRate,string newBaseRateName);
			void setBaseRateExpression(std::function<double()> expression) {
				baseRateExpression = std::move(expression);
			}
			virtual void resetBaseRateFromSystemParamter();
			void applyZeroOrderVolumeScaling(Compartment* productCompartment);
			void refreshZeroOrderVolumeFactor();
			void setReactantVolumeCompartments(const vector<Compartment*>& compartments);
			void refreshReactantVolumeFactor();
			bool usesZeroOrderVolumeScaling() const { return zeroOrderVolumeScaling; }

			void setTraversalLimit(int limit) { this->traversalLimit = limit; };

			virtual double get_a() const { return a; };
			virtual void printDetails() const;
			void fire(double random_A_number);
			// AS2023 - additional call sig to use with reaction firing tracking. The call
			// will now return a log the event
			string fire(double random_A_number, bool track);

			//For DOR reactions
			virtual void notifyRateFactorChange(Molecule * m, int reactantIndex, int rxnListIndex) = 0;
			/* The rate factors this rule's local functions gave its reactants
			 * that were negative when taken, read again now the counts are
			 * settled (System::refusePendingNegativeRateFactors): why the first
			 * still negative is refused, or empty. Clears the list. */
			virtual string takePendingNegativeRateFactors() { return ""; }
			virtual int getDORreactantPosition() const { cerr<<"Trying to get DOR reactant Position from a reaction that is not of type DOR!"<<endl;
															cerr<<"this is an internal error, and so I will quit."<<endl; exit(1); return -1; };
			virtual int getDORreactantPosition2() const { cerr<<"Trying to get DOR reactant Position2 from a reaction that is not of type DOR2!"<<endl;
															cerr<<"this is an internal error, and so I will quit."<<endl; exit(1); return -1; };

			//RuleMonkey mode
			void setUseRuleMonkey(bool flag) { useRuleMonkey = flag; };
			bool getUseRuleMonkey() const { return useRuleMonkey; };

			virtual void pickRuleMonkeyMappingSets(double randNumber) const = 0;

			//The main virtual functions that must be implemented in all implementing classes
			virtual void init() = 0; //called when the reaction is added to the system
			virtual void prepareForSimulation() = 0; //called once everything is added to the system
			virtual bool tryToAdd(Molecule *m, unsigned int reactantPos) = 0;
			/* Membership refresh callers already walk a MoleculeType's reaction
			 * vector, so the local reaction-list index is available without the
			 * system-wide rxnId/position lookup.  The default preserves the
			 * existing behavior for reaction classes that do not use it. */
			virtual bool tryToAddWithIndex(Molecule *m, unsigned int reactantPos,
					int rxnIndex) {
				(void)rxnIndex;
				return tryToAdd(m, reactantPos);
			}
			/* Same membership update as tryToAdd(), with a conservative indication
			 * of whether the reaction's propensity may have changed.  The default
			 * keeps the legacy behavior for reaction classes whose membership
			 * updates are not instrumented. */
			virtual bool tryToAddAndReportChange(
					Molecule *m, unsigned int reactantPos) {
				tryToAdd(m, reactantPos);
				return true;
			}
			virtual bool tryToAddAndReportChangeWithIndex(
					Molecule *m, unsigned int reactantPos, int rxnIndex) {
				(void)rxnIndex;
				return tryToAddAndReportChange(m, reactantPos);
			}
			virtual void remove(Molecule *m, unsigned int reactantPos) = 0;

			virtual double update_a() = 0;
			/* Whether this reaction can use a conservative, endpoint-local
			 * membership refresh after it fires. */
			virtual bool usesIncrementalMembership() const { return false; }
			/* Whether propensity-zero entries can be omitted from an
			 * order-preserving direct-selector scan.  Reaction classes with
			 * unusual update paths keep the legacy selector behavior. */
			virtual bool supportsSparseSelection() const { return false; }
			/* Whether the product list can be limited to explicitly mapped
			 * molecules for this firing. */
			virtual bool canUseDirectProductList() const { return false; }
			/* Whether every membership entry on a molecule type can be omitted
			 * when that molecule is only an indirect product of this firing. */
			virtual bool canSkipIndirectMembership(
					ReactionClass *firedReaction) const { return false; }
			/* Whether shouldUpdateMembership() depends only on the molecule type.
			 * This permits one decision vector to be reused for all molecules of a
			 * type during a compact EnergyPattern firing. */
			virtual bool membershipDecisionIsTypeInvariant() const { return false; }
			/* Describe the endpoint changes made by a compact EnergyPattern fire. */
			virtual bool getIncrementalMembershipChange(
					IncrementalMembershipChange &change) const { return false; }
			/* Supply static information for the compact EnergyPattern membership
			 * index maintained by MoleculeType.  The index is only an optional
			 * candidate filter; the normal virtual predicates still decide each
			 * selected reaction. */
			virtual bool getCompactMembershipIndexInfo(
					unsigned int reactantPos,
					int &reactionCenterComponent,
					std::uint64_t &contextComponentMask,
					unsigned int &minimumContextComponents) const {
				(void)reactantPos;
				(void)reactionCenterComponent;
				(void)contextComponentMask;
				(void)minimumContextComponents;
				return false;
			}
			/* Describe a simple EnergyPattern partner-side pool dependency. */
			virtual bool getCompactPartnerPoolInfo(
					unsigned int reactantPos,
					int &partnerComponent) const {
				(void)reactantPos;
				(void)partnerComponent;
				return false;
			}
			/* Refresh a shared compact partner pool without rebuilding a
			 * per-reaction membership entry. */
			virtual bool refreshCompactPartnerPool(
					Molecule *m, unsigned int reactantPos) {
				(void)m;
				(void)reactantPos;
				return false;
			}
			/* Whether this reaction's propensity is exactly factored into a
			 * weighted-side factor and the shared compact partner-pool size. */
			virtual bool supportsCompactPartnerPoolUpdate() const { return false; }
			/* Whether the shared pool dependency can be represented as a selector
			 * scale without reevaluating this reaction on every pool mutation. */
			virtual bool supportsCompactPartnerPoolScale() const { return false; }
			virtual CompactPartnerPool *getCompactPartnerPool() const { return 0; }
			virtual double getCompactPartnerPoolCoefficient() const { return 0.0; }
			virtual double update_a_for_compact_partner_pool(int poolSize) {
				(void)poolSize;
				return update_a();
			}
			/* Refine an endpoint-local membership decision using the current
			 * post-event molecule state.  Called only after shouldUpdateMembership()
			 * has accepted the candidate; the default preserves legacy behavior. */
			virtual bool shouldUpdateMembershipForChange(
					Molecule *m,
					const IncrementalMembershipChange &change) const { return true; }
			/* Whether membership mutations can defer update_a() until all direct
			 * products from the current compact EnergyPattern event are processed. */
			virtual bool supportsDeferredMembershipUpdate() const { return false; }
			/* Give specialized reactions a chance to reject a stale mapping before
			 * product preparation and membership work.  The default preserves the
			 * legacy transformation-time checks. */
			virtual bool checkPreFireConditions(MappingSet **mappingSets) const {
				(void)mappingSets;
				return true;
			}
			/* Mark this reaction once per deferred membership batch. */
			bool markDeferredMembershipUpdate(unsigned long long generation) {
				if (deferredMembershipUpdateGeneration == generation)
					return false;
				deferredMembershipUpdateGeneration = generation;
				return true;
			}
			bool hasDeferredMembershipUpdate(unsigned long long generation) const {
				return deferredMembershipUpdateGeneration == generation;
			}
			/* Whether this reaction's rate reads an observable (issue #115). */
			void markReadsObservable() {
				readsObservable = true;
				if (system != 0) system->noteObservableDependentReaction();
			}
			bool getReadsObservable() const { return readsObservable; }
			/* Mark this reaction once per firing whose updates are held (issue #115). */
			bool markDeferredFiringUpdate(unsigned long long generation) {
				if (deferredFiringUpdateGeneration == generation)
					return false;
				deferredFiringUpdateGeneration = generation;
				return true;
			}
			/* Return false when the supplied product cannot affect this reaction's
			 * membership or mapping-local rate factors. */
			virtual bool shouldUpdateMembership(Molecule *m,
					ReactionClass *firedReaction,
					bool directProduct) const { return true; }



			/* turn the tag of this guy on */
			void tag() { tagged = true; };


			virtual int getReactantCount(unsigned int reactantIndex) const = 0;
			virtual int getCorrectedReactantCount(unsigned int reactantIndex) const = 0;
			virtual void printFullDetails() const = 0;

			TransformationSet *getTransformationSet() const { return transformationSet; }
			void setMatchOnce(unsigned int reactantIndex, bool val) {
				if (reactantIndex < n_reactants) matchOncePerReactant[reactantIndex] = val;
			}
			bool getMatchOnce(unsigned int reactantIndex) const {
				return (reactantIndex < n_reactants) ? matchOncePerReactant[reactantIndex] : false;
			}

			/* True when this reactant's matches must be counted once per complex
			 * rather than once per molecule; see contextCountsPerComplex below. */
			bool getCountsPerComplex(unsigned int reactantIndex) const {
				return (reactantIndex < n_reactants) ? contextCountsPerComplex[reactantIndex] : false;
			}
			bool hasContextPerComplexReactant() const {
				for (unsigned int i = 0; i < n_reactants; ++i) {
					if (contextCountsPerComplex[i]) return true;
				}
				return false;
			}
			virtual void markContextReactantsMayShareComplexes() {}

			/* How many of this reaction's matches for reactant `reactantIndex`
			 * lie in the complex that holds molecule m; see deletesWholeComplex. */
			int countMatchesInComplex(unsigned int reactantIndex, Molecule *m);

			/* The list or tree that holds the matches of reactant r. */
			virtual ReactantContainer *getReactantContainer(unsigned int r) const { return 0; }

			/* NFinput splits a rule with a symmetric component in its reaction
			 * centre into one reaction per permutation (name_sym1, _sym2, ...).
			 * Each holds its own share of the matches of a reactant whose
			 * components it permutes, so fire() counts such a reactant over the
			 * permutations that differ from this one in that reactant alone:
			 * siblings[k] lists them for reactant k (this reaction not among
			 * them). */
			void setPermutationSiblings(const vector < vector <ReactionClass *> > &siblings) {
				permutationSiblings = siblings;
			}

			/* Whether fire() may thin a reactant counted once per match back to
			 * once per complex (see deletesWholeComplex).  Thinning gives each
			 * complex the rate of one match only when the rate law is linear in
			 * the reactant's count; a Michaelis-Menten law is not. */
			virtual bool canThinToOncePerComplex() const { return true; }

			/* Whether update_a() multiplies volumeConversionFactor directly rather
			 * than folding reactant compartment conversion into baseRate. */
			virtual bool appliesVolumeConversionFactor() const {
				return reactionType == OBS_DEPENDENT_RXN;
			}


			void setRxnId(int rxnId) { this->rxnId = rxnId; };
			int getRxnId() const { return rxnId; };


			void turnOff_OnTheFlyObs() { onTheFlyObservables=false; };


			void setTotalRateFlag(bool totalRate) { totalRateFlag = totalRate; };
			/* Whether to use reaction connecitivity for updating molecule
			 * membership
			 * Arvind Rasi Subramaniam
			 */
			void setConnectivityFlag(bool flag) { useConnectivity = flag; };


			// _NETGEN_
			void set_match( vector <MappingSet *> & match_set );
			void apply( vector <Molecule *> & product_molecules );
			bool tagged;


			// Use by Arvind Rasi Subramaniam to speed up simulations
			// by inferring connectivity beforehand
			void appendConnectedRxn(ReactionClass * rxn);
			void appendPreConnectedRxn(ReactionClass * rxn);
			bool isReactionConnected(ReactionClass * rxn);
			int getNumConnectedRxns() {return connectedReactions.size();};
			ReactionClass * getconnectedRxn(int rxn2_id) {return connectedReactions.at(rxn2_id);};

			double volumeConversionFactor;

			// Methods to identify connected reactions within NFsim
			// Gateway method
			void identifyConnectedReactions();

			// Called from within Transformation Set to check connectivity
			bool areMoleculeTypeAndComponentPresent(MoleculeType * mt, int cIndex);
			bool isTemplateCompatible(TemplateMolecule * t);
			bool isTemplateCompatibleWithSharedComponent(TemplateMolecule * t);
			/* Whether this rule's matches or reactant counts depend on which
			 * complex each molecule is in, not only on the molecule's neighbors. */
			bool dependsOnComplexMembership() const;
			/* Whether the rule's propensity depends on bonds inside a complex,
			 * not only on which complex each molecule is in. */
			bool dependsOnComplexTopology() const;
			/* Whether a reactant pattern joins molecules with '.' but no bond,
			 * as in A().B(). */
			bool hasDisjointReactantPattern() const;
			/* Whether the rule has reactants but no recorded templates, so the
			 * connectivity matrix cannot reason about it. */
			bool lacksConnectivityTemplates() const;
			/* Whether the rule moves a whole complex to another compartment. */
			bool hasMoveConnectedTransform() const;
			bool isDirectProductMolecule(Molecule *molecule,
					bool compactDirectProducts) const;

		protected:
			virtual void pickMappingSets(double randNumber) const=0;

			bool useRuleMonkey;

			int rxnId;

			/* if this reaction is tagged, it outputs a message everytime it is fired */
			
			string name;
			int reactionType;
			unsigned int n_reactants;
			unsigned int n_mappingsets;

			System * system;

			double baseRate;
			string baseRateParameterName;
			std::function<double()> baseRateExpression;
			Compartment* zeroOrderCompartment = 0;
			bool zeroOrderVolumeScaling = false;
			double zeroOrderUnscaledBaseRate = 0.0;
			double reactantVolumeConversionFactor = 1.0;
			double reactantUnscaledBaseRate = 0.0;
			bool reactantVolumeScaling = false;
			vector<Compartment*> reactantVolumeCompartments;
			double a;
			unsigned int fireCounter;
			unsigned long long deferredMembershipUpdateGeneration = 0;
			unsigned long long deferredFiringUpdateGeneration = 0;
			bool readsObservable = false;

			unsigned int traversalLimit;

			/* Used for scanning all reactants and products to infer connectivity
			 * Arvind Rasi Subramaniam
			 */
			vector <TemplateMolecule *> allReactantTemplates;
			vector <TemplateMolecule *> allProductTemplates;
			/* Maintain a list of connected reactions whose reactant numbers
			 * might change upon firing this reaction.
			 * Arvind Rasi Subramaniam
			 */
			vector <ReactionClass *> connectedReactions;

			TemplateMolecule **reactantTemplates;
			TransformationSet * transformationSet;
			MappingSet **mappingSet;

			bool onTheFlyObservables;
			bool isDimerStyle;

			list <Molecule *> products;
			list <Molecule *>::iterator molIter;
			vector <unsigned int> productComponentSizes;
			bool productComponentsTruncated;

			// remember the molecule type of each product molecule a with typeII dependencies
			list <MoleculeType *> typeII_products;
			list <MoleculeType *>::iterator typeII_iter;
			/* Per product complex, whether it holds a molecule that carries a
			 * complex-scoped local function (see fire()). */
			vector <char> productComplexHoldsCarrier;

			//Used by the reaction class to make sure that it only updates
			//each complex once (for observables, and matchOnce reactants)
			vector <int> updatedComplexes;
			vector <Complex*> productComplexes;  // Justin 24Jun12
			vector <Complex*>::iterator complexIter; // Justin 24Jun12


			/* flag to identify if the macroscopic vs. microscopic rate is to
			 * be used (TotalRate = macroscopic)
			 */
			bool totalRateFlag;

			/* flag population reactants */
			bool *isPopulationType;

			/* flag for MatchOnce */
			bool *matchOncePerReactant;

			/* True for a reactant the rule does not transform, when the system is
			 * tracking complexes.  BioNetGen gives such a pattern one reaction
			 * instance per matching COMPLEX, however many molecules inside that
			 * complex match it, because every embedding yields the identical
			 * reaction.  NFsim enumerates matches per molecule, so without this it
			 * over-counts any multi-subunit context -- a homodimeric enzyme twice,
			 * a homotrimer ring three times, a scaffold carrying two copies twice.
			 * Requires complex bookkeeping: with it off every molecule reports
			 * complex id -1 and there is no way to tell the cases apart. */
			bool *contextCountsPerComplex;

			/* True for a reactant the rule deletes as a whole species (a Delete
			 * with no DeleteMolecules), which removes the complex its match sits
			 * in.  BioNetGen counts such a reactant once per complex, however
			 * many matches the complex holds, since every match deletes the same
			 * species; MatchOnce asks for the same counting.  The reactant list
			 * holds one mapping set per match, so the propensity counts a complex
			 * once per match, and fire() thins a pick back to once per complex;
			 * see thinsToOncePerComplex(). */
			bool *deletesWholeComplex;

			/* Per reactant, the other reactions NFinput made from this one's
			 * rule that permute only that reactant; see setPermutationSiblings(). */
			vector < vector <ReactionClass *> > permutationSiblings;

			/* Whether fire() thins a pick of reactant r to once per complex: it
			 * is deleted whole or carries MatchOnce, and is not already counted
			 * per complex (contextCountsPerComplex) or a population. */
			bool thinsToOncePerComplex(unsigned int r) const {
				return (deletesWholeComplex[r] || matchOncePerReactant[r]) &&
						!contextCountsPerComplex[r] && !isPopulationType[r];
			}

			/* if population reactants are identical, this is the discrete
			 * count correction for calculating the ratelaw
			 */
			int *identicalPopCountCorrection;

			/*JJT: vector for storing multiple mapping sets, to address a case involing molecules with symmetric components
			* that could lead to molecules mapping to reactions more than once
			*/
			vector<MappingSet*> symmetricMappingSet;
			bool comparisonResult;

			/* Per reactant, whether a molecule can match its pattern in more than
			 * one way that the rule tells apart, at a symmetric component (see
			 * TemplateMolecule::compareAll()). */
			vector<bool> reactantMayFork;

			/* Maps m onto reactant reactantPos in every way the rule tells apart,
			 * and leaves rl holding one mapping set per match: those m held
			 * already are kept, and the rest go. */
			void updateListMatches(Molecule *m, unsigned int reactantPos,
					ReactantList *rl, int rxnIndex);

			/* Takes every match m holds at rxnIndex out of rc. */
			void removeAllMatches(Molecule *m, int rxnIndex, ReactantContainer *rc);
			/* Compact EnergyPattern reactions have a tiny endpoint set; keep that
			 * set contiguous and retain the hash set for large connected products. */
			vector<Molecule *> directProductMoleculeList;
			/* Reused only when connectivity-aware membership updates are enabled.
			 * Allocate it lazily so compact EnergyPattern reactions do not carry a
			 * hash table that they never use. */
			unordered_set<Molecule *> *directProductMolecules;
			/* Cached per-molecule-type decisions for indirect products of a compact
			 * energy firing. */
			unordered_map<MoleculeType *, bool> indirectMembershipDecisions;
			/* whether to use reaction connectivity for updating molecule
			 * membership
			 * Arvind Rasi Subramaniam
			 */
			bool useConnectivity;
	};













	//!  Container to dynamically keep track of all system complexes.
	/*!
	    @author Michael Sneddon
	*/
	class Complex
	{
		public:
			Complex(System * s, int ID_complex, Molecule * m);
			~Complex();


			bool isAlive();
			int getComplexID() const { return ID_complex; };
			int getComplexSize() const {return complexMembers.size();};
			int getMoleculeCountOfType(MoleculeType *m);
			Molecule * getFirstMolecule() { return complexMembers.front(); };

			void mergeWithList(Complex * c);


			void updateComplexMembership(Molecule * m);


			void refactorToNewComplex(int new_ID_complex);

			void emptyComplexForever() {};

			static const int UNIFORM = 0;
			static const int FIXED_POINT = 1;
			static const int DIFFUSE_3D = 2;


			void printDegreeDistribution();
			void getDegreeDistribution(vector <int> &degreeDist);
			void printDetails();
			void printDetailsLong();

			//Diffusion functions
			double getDistance(Complex * c) {return 1000.0; };
			double getXpos() { return 0; };
			double getYpos() { return 0; };
			double getZpos() { return 0; };

			// get canonical label
			string getCanonicalLabel ( );
			// check if this is canonical
			bool isCanonical ( ) const { return is_canonical; };
			// unset canonical flag
			void unsetCanonical ( ) { is_canonical = false; };

			// Species observable cache (Issue #65)
			void setSpeciesObsDirty() { _speciesObsDirty = true; }
			bool isSpeciesObsDirty() const { return _speciesObsDirty; }
			int* getSpeciesObsCache() { return _speciesObsCache; }
			int getSpeciesObsCacheSize() const { return _speciesObsCacheSize; }
			void ensureSpeciesObsCache(int requiredSize);
			void clearSpeciesObsDirty() { _speciesObsDirty = false; }

			//This is public so that anybody can access the molecules quickly
			list <Molecule *> complexMembers;
			list <Molecule *>::iterator molIter;

		protected:
			// generate a canonical label using Nauty
			void   generateCanonicalLabel ( );

			System * system;
			int ID_complex;

			bool    is_canonical;
			string  canonical_label;

			int*   _speciesObsCache;
			int    _speciesObsCacheSize;
			bool   _speciesObsDirty;

		private:

	};

	//!  Node object for creating labeled graphs from NFsim complexes.
	/*!
	    @author JustinHogg
	*/
	class Node
	{
	    public:
	        // constructor
	        Node ( Molecule * mol, int comp )
				: molecule(mol), component(comp), label( mol->getLabel(comp) ), index(-1) { };

	        // get methods
	        Molecule *  getMolecule ( ) const { return molecule; };
	        int         getComponent ( ) const { return component; };
	        string      getLabel ( ) const { return label; };
	        int         getIndex ( ) const { return index; };

	        // set methods
	        void  setIndex ( int val ) { index = val; };

	        // check if this is a molecule
	        bool  isMolecule ( ) const { return component == IS_MOLECULE; };

	        // compare methods
	        static bool less_by_label ( Node * node1, Node * node2 )
	        {   return node1->label < node2->label;   };

	        static bool less_by_index ( Node * node1, Node * node2 )
	        {   return node1->index < node2->index;   };

	        // definition
	        static const int IS_MOLECULE;

	    protected:

	        Molecule *  molecule;
	        int         component;
	        string      label;
	        int         index;
	};

	typedef  pair < Molecule *, int >  node_t;
	typedef  pair < node_t, Node * >   node_index_t;

}

#endif /*NFCORE_HH_*/
