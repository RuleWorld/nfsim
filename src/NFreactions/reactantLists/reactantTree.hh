

#ifndef REACTANTTREE_HH_
#define REACTANTTREE_HH_


#include "../NFreactions.hh"

namespace NFcore
{
	//Forward Declarations
	class TransformationSet;
	class MappingSet;
	class ReactantContainer;
	class System;
	class MoleculeType;


	//!  Maintains a tree of MappingSets needed by Distribution of Rates Reactions
	/*!
	 *  This is one of the more complex classes in NFsim.  It is written in order to handle
	 *  distribution of rates reactions.  These types of reactions have many reactants, but
	 *  each reactant can participate with a different rate.  The rate is determined by the
	 *  set of molecules that the reactant is connected to.  Therefore, we need a tree (or we could have also
	 *  used logarithmic classes) to efficiently select the next reactant weighted by
	 *  each of its propensities.
	 *
	 *  A key example of this is in the chemotaxis system.  Clusters of receptors influence
	 *  the rate of CheA autophosphorylation.
	 *
	 *
	 */
	class ReactantTree : public ReactantContainer {


		public:

			/*!
				Create a reactant tree, based on the given transformation set (so we can create mappings
				at the given reactant index.  The tree will be initialized such that it can immediately
				hold the number of objects specified by the init_capacity.
			*/
			ReactantTree(unsigned int reactantIndex, TransformationSet *ts,
					unsigned int init_capacity, System *system = 0);


			/*!
				Standard deconstructor for the tree
			*/
			virtual ~ReactantTree();

			/*!
				Returns the number of mappingSets that have been added to this tree
			*/
			virtual int size() const { return n_mappingSets; };

			/*!
				Adds a new MappingSet to this tree and returns a pointer to the new mapping set for you
				to map (usually by comparing to some template molecule).  Warning: even if you don't use
				this mapping set, it will be counted until you pop it or remove it! (see removeMappingSet()).  This has
				a special behavior in the ReactantTree.  This method merely gets you a pointer to the next
				available mappingset: if you decide to keep the mapping, you have to confirm it. Confirming
				the mapping actually places it in the tree.  If you don't do this, it won't ever be selected
				by the tree.
			*/
			virtual MappingSet * pushNextAvailableMappingSet();


			/*!
				Once you have pushed on the next available mappingSet, you have to confirm that push.  In
				the event that mappingsets are cloned, this will confirm all mappingsets that have been
				cloned off of the given mapping set.
			*/
			void confirmPush(int mappingSetId, double rateFactor);



			/*!
				Removes the very last mappingSet that was added to the list.  You should actually now
				use the removeMappingSet function instead, just to be careful.
			*/
			virtual void popLastMappingSet();

			/*!
				Removes the mapping set with the specified mappingSetId.  Be careful here: make sure the mapping
				set is actually on the list before trying to remove or else this will give you an error!
			*/
			virtual void removeMappingSet(unsigned int mappingSetId);


			/*!
				This is the key utility of a reactant tree: given a random value, we can select the next reactant
				to fire with this function that weights the selection of any particular reactant by
			*/
			void pickReactantFromValue(MappingSet *&ms, double value, double baseRate);

			/*!
				When a local function value changes, it must update the value in the reactant tree.  This
				method allows you to update values without changing the mappingSet membership of this tree.
			 */
			bool updateValue(unsigned int mappingSetId, double newRateFactor);

			/*!
				Returns a MappingSet so that a DOR can evaluate a local function on it.
			 */
			virtual MappingSet * getMappingSet(unsigned int mappingSetId) const;

			/*!
				Returns the MappingSet at a position in the flat mappingSets array, so
				callers can walk the live entries alongside getRateFactor(), which is
				indexed the same way.  ReactantList offers the same accessor.
				
			 */
			virtual MappingSet * getMappingSetByIndex(unsigned int index) const { return mappingSets[index]; }

			/*! True once any molecule mapped into this container has belonged to a
			    complex of more than one molecule.  While it is false no complex can
			    hold two matches, so the distinct-complex count is just size() and the
			    O(n) scan can be skipped -- which is the common case for catalytic
			    rules over large monomer pools.  Conservative: a stale true only
			    costs the scan. */
			void noteMappedComplexSize(int complexSize) {
				if (complexSize > 1) anyMultiMoleculeComplex = true;
			}
			/*! bngsim: a scan that finds every match in a complex of its own
			    clears the mark, and the finding holds until a merge moves a
			    molecule of the matched type into another complex (a split cannot
			    put two matches in one complex).  So the mark is made only by
			    noteMappedComplexSize(); without this, v2.0.2 marked a list after
			    every merge or split for the rest of the run, and every count
			    after that sorted the whole list.  A list built without a System
			    is marked and read as upstream does. */
			void markMayShareComplexes();
			bool mayShareComplexes() const;
			void noteDistinctComplexes(uint64_t topoGen);
			uint64_t getMutationGen() const { return mutationGen; }
			void restoreMutationGen(uint64_t gen) { mutationGen = gen; }
			bool getCachedDistinctComplexCount(uint64_t topoGen, int &out) const {
				if (cachedDistinctComplexCount >= 0 &&
					cachedDistinctComplexMutationGen == mutationGen &&
					cachedDistinctComplexTopologyGen == topoGen) {
					out = cachedDistinctComplexCount;
					return true;
				}
				return false;
			}
			void setCachedDistinctComplexCount(uint64_t topoGen, int count) const {
				cachedDistinctComplexCount = count;
				cachedDistinctComplexMutationGen = mutationGen;
				cachedDistinctComplexTopologyGen = topoGen;
			}



			/*!
				Outputs basic details about this tree - used only for debugging, because
				it really does print out everything
			*/
			virtual void printDetails() const;




			/*!
				Returns the combined rate factor sum of this tree, which is needed by
				the DOR reactionclass in order to properly update its propensity
			*/
			double getRateFactorSum() const {
				return singleMappingFastPath
					? singleMappingRateFactor : leftRateFactorSum[0];
			};

			double getRateFactor(int mappingSetArrayIndex) const;


			/*!
				Returns the depth of the tree (which you shouldn't ever really need...)
			*/
			int getDepthOfTree() const { return treeDepth; };


		protected:

			/*!
				Removes a mapping set from the tree only.  This method should only be
				used by the tree!
			*/
			void removeFromTreeOnly(int msTreeArrayPosition, unsigned int mappingSetId);

			/*!
				If we try to add more than this tree can handle, we have to expand it.  Because
				the tree is a complete binary tree, this will necessarily double its capacity,
				or enlarge it more depending on the given new capacity.
			*/
			void expandTree(int newCapacity);

			/*!
				Navigates down the tree picking the side with the least number of elements,
				updating element counts and rate factors along the way, and returning
				the final node index. Used by expandTree and confirmPush.
			*/
			unsigned int navigateAndInsertTree(unsigned int firstTreeIndex, int* lElementCount, int* rElementCount, double* lRateFactorSum, double rateFactor);


			bool anyMultiMoleculeComplex;
			/*! bngsim: the topology generation at which a scan last found
			    every match in a complex of its own; 0 if never. */
			uint64_t distinctAtTopologyGen;
			/*! bngsim: the type of the molecule each match is read off; 0 if
			    unknown, when any merge counts. */
			MoleculeType *rootType;
			TransformationSet *ts;       //Keeps track of the set of transformations
			System *system;              //System used for opt-in profiling
			unsigned int reactantIndex;  //the index of the tree

			//Basic tree parameters and constants
			int maxElementCount;
			int treeDepth;
			int numOfNodes;

			//The tree stored as 3 arrays indexed as:
			// Children are at 2i and 2i+1
			// Parent is at i/2 (using integer division)
			// root is at index 1
			// index 0 is empty and always zero
			double * leftRateFactorSum;
			int * leftElementCount;
			int * rightElementCount;

			//The actual list of mappingSets, stored as a list
			MappingSet ** mappingSets;



			/////  below are three arrays that are necessary to quickly grab a particular
			////   mappingSet from the tree or vice versa

			//Given a mappingSet Id, this tells us what position it is in
			//in the mappingSets array
			int * msPositionMap;

			//Given a mappingSet Id, this tells us what position it is in
			//in the actual tree
			int * msTreePositionMap;

			//Given a tree position index, this tells us the mappingSet Id
			//which we can use to get our mappingSet out of the mappingSets array
			int * reverseMsTreePositionMap;


			//The number of mappingSets currently set
			int n_mappingSets;

			//The index of the first molecule in the tree
			unsigned int firstMappingTreeIndex;

			/* A compact EnergyPattern tree normally contains one weighted molecule.
			 * Keep its rate in a scalar so updates and selection do not walk the
			 * otherwise-required binary tree.  The arrays remain authoritative after
			 * a second mapping is added. */
			bool singleMappingFastPath;
			unsigned int singleMappingId;
			double singleMappingRateFactor;

			void materializeSingleMappingTree();
			void refreshSingleMappingFastPath();

			/* bngsim: a bound on the rounding the running sums in
			 * leftRateFactorSum carry, in ulps: the sum of the totals the
			 * updates have left since the tree was last summed afresh. */
			double rateFactorRoundingMass;
			/* bngsim: how many leaves hold a nonzero rate factor, kept
			 * exactly, so a total of zero can be told apart from a total
			 * that rounding has brought to zero. */
			int nonzeroLeafCount;
			void noteLeafRateFactorChange(double oldRateFactor, double newRateFactor);
			void noteRateFactorSumUpdate();
			void resumRateFactorSums();
			double resumRateFactorSubtree(unsigned int node, int &nonzeroLeaves);

			uint64_t mutationGen;
			mutable int cachedDistinctComplexCount;
			mutable uint64_t cachedDistinctComplexMutationGen;
			mutable uint64_t cachedDistinctComplexTopologyGen;
	};
}







#endif /* REACTANTTREE_HH_ */
