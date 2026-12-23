#ifndef TRANSFORMATIONSET_HH_
#define TRANSFORMATIONSET_HH_


#include "../NFreactions.hh"
#include <algorithm>
#include <set>
#include <unordered_map>
#include <unordered_set>
#include <vector>
#include <utility>

using namespace std;

namespace NFcore
{
	//Forward declarations
	class Transformation;
	class AddSpeciesTransform;
	class AddMoleculeTransform;
	class TemplateMolecule;
	class Molecule;
	class SpeciesCreator;
	class MoleculeCreator;
	class ReactionClass;
	class Compartment;


	//!  Maintains a set of Transformation objects for a ReactionClass
	/*!
	 	This class is one of the core pieces of a ReactionClass.  It maintains the
	 	set of Transformation objects for each of the reactants in the ReactionClass.
	 	Therefore, it knows about the TemplateMolecules of the ReactionClass; it knows
	 	how to generate MappingSet objects for the ReactantLists; it knows how to
	 	create MappingGenerator objects for TemplateMolecules; it knows how to execute
	 	the set of Transformations; and finally, it knows how to generate the list of
	 	product molecules that are generated from firing a reaction rule.  To use this
	 	class, first create your TemplateMolecule objects for your ReactionClass.  Create
	 	a TransformationSet from the TemplateMolecule vector (the vector should be created
	 	such that each element of the vector is a reactant in the ReactionClass).  Add
	 	as many Transformations to the set as you like using the TransformationSet static
	 	functions.  Finally, call the finalize() function to finish setting upt the
	 	TransformationSet.  Then you can use this TransformationSet to create a ReactionClass
	 	with ease.  Really, this is all easier than it sounds! (see simple_system.hh and
	 	simple_system.cpp )
	    @author Michael Sneddon
	 */
	class TransformationSet
	{
		struct ReactantFilter {
			int reactantIndex;
			TemplateMolecule *pattern;
			bool isExclude;
			map<string, TemplateMolecule*> parsedTemplates;
		};

		struct ProductFilter {
			int productIndex = -1;
			int clauseId = 0;
			TemplateMolecule *pattern = 0;
			bool isExclude = false;
			bool anchorIsAdded = false;
			int anchorAddIndex = -1;
			int anchorReactantIndex = -1;
			int anchorMappingIndex = -1;
			vector<int> anchorBondPath;
			map<string, TemplateMolecule*> parsedTemplates;
		};

		public:

			/*!
			 	Creates a new TransformationSet from the given vector of TemplateMolecules.
			 	This takes care of setting everything up in the TemplateMolecules (such as
			 	adding MappingGenerators).  Be sure to call finalize() before using this
			 	in a ReactionClass!
				@author Michael Sneddon
			*/
			TransformationSet(vector <TemplateMolecule *> reactantTemplates);

			/*!
			 	Creates a new TransformationSet that includds addMolecule
			 	Transformations
				@author Justin Hogg
			*/
			TransformationSet(vector <TemplateMolecule *> reactantTemplates,
					          vector <TemplateMolecule *> addMoleculeTemplates );

			/*!
				Destroys the TransformationSet and associated Transformation objects.
				@author Michael Sneddon
			*/
			~TransformationSet();

			// this duplicates getNreactants below. Can we remove?  --Justin
			int getNumOfReactants()   const { return n_reactants; };

			/*!
				Adds a state change transformation on the given TemplateMolecule (that must have been included
				in the original vector of TemplateMolecules) along with the stateName and final value
				of the state to be transformed.
				@author Michael Sneddon
			*/
			bool addStateChangeTransform(TemplateMolecule *t, string cName, int finalStateValue);

			/*!
				Adds a state change transformation on the given TemplateMolecule (that must have been included
				in the original vector of TemplateMolecules) along with the stateName and final value
				of the state to be transformed.
				@author Michael Sneddon
			*/
			bool addStateChangeTransform(TemplateMolecule *t, string cName, string finalStateValue);

			/*!
				Adds an increment state change to the given templateMolecule
				@author Michael Sneddon
			*/
			bool addIncrementStateTransform(TemplateMolecule *t, string cName);

			/*!
				Adds an decrement state change to the given templateMolecule
				@author Michael Sneddon
			*/
			bool addDecrementStateTransform(TemplateMolecule *t, string cName);


			/*!
				Adds a binding reaction between the two given TemplateMolecules at the specified
				binding sites.
				@author Michael Sneddon
			*/
			bool addBindingTransform(TemplateMolecule *t1, string bSiteName1, TemplateMolecule *t2, string bSiteName2);

			/*!
				Adds a binding reaction between the two given TemplateMolecules at the specified
				binding sites for molecules that are newly created by the current rule (so as to
				avoid any null condition checks.
				@author Michael Sneddon
			*/
			bool addNewMoleculeBindingTransform(TemplateMolecule *t1, string bSiteName1, TemplateMolecule *t2, string bSiteName2);


			/*!
				Adds an unbinding reaction at the given site of the given TemplateMolecule.
				Pass separatesProducts=true when the rule writes "+" between the two
				molecules the bond joins, so that checkMolecularity() refuses to fire
				the rule on a bond whose removal would leave them connected.  Pass
				keepsProductsConnected=true when it writes "." between them, so that
				the rule is refused when they would come apart.
				@author Michael Sneddon
			*/
			bool addUnbindingTransform(TemplateMolecule *t, string bSiteName, TemplateMolecule *t2, string bSiteName2, bool separatesProducts=false, bool keepsProductsConnected=false);

			/*!
				Records a molecule that the rule keeps but that is bonded, in the
				reactant pattern, to a molecule the rule deletes.  productPattern is the
				number of the product pattern the rule writes it in.  Deleting a molecule
				deletes its bonds, so checkMolecularity() can then require the molecules
				left behind to end up in different complexes where the rule writes "+"
				between them, and in one complex where it writes ".".  Deleted molecules
				that are bonded to one another in the reactant pattern share a cluster
				number, because what they leave behind has to be judged together.
			*/
			bool addSurvivorOfDeletedMolecule(TemplateMolecule *survivor, int cluster, int productPattern);

			/*!
				Places the molecule matched by t, a molecule of a reactant pattern, in
				product pattern productPattern, for a rule with several product
				patterns.  checkMolecularity() then requires molecules placed in
				different product patterns to end up in different complexes ("+"),
				and molecules placed in one product pattern to end up in one
				complex (".").  group numbers the part of the product pattern that
				the rule's own bonds hold together, through molecules it creates
				too: molecules placed with one group need no test between them.
				The loader places one molecule for each part that the bonds hold
				together without a created molecule, since the others stay bonded
				to it.  t must be a molecule the rule already maps: a mapping added
				for placement would change how the rule counts its matches.
			*/
			bool addProductPlacement(TemplateMolecule *t, int productPattern, int group);


			/*!
				Adds a delete rule to the given TemplateMolecule.
				@author Michael Sneddon
			*/
			bool addDeleteMolecule(TemplateMolecule *t, int deletionType);


			/*!
				Adds a decrement population transform to the given TemplateMolecule.
				@author Justin Hogg
			*/
			bool addDecrementPopulation(TemplateMolecule *t);

			/*!
				Adds a move transformation to the given TemplateMolecule to move it to a 
				specified compartment.
				@author Achyudhan
			*/
			bool addMoveTransform(TemplateMolecule *t, Compartment *c, bool moveConnected = false,
				bool isSpeciesTransport = false, Compartment *sourceCompartment = NULL,
				bool flipOrientation = false, System *system = NULL);

			/*!
				Adds a create species transform (this was formerly "addAddMolecule")
				@author Michael Sneddon
			*/
			bool addAddSpecies( SpeciesCreator * sc );

			/*!
				Adds a create molecule transform
				@author Justin Hogg
			*/
			bool addAddMolecule( MoleculeCreator * mc );

			/*!
				Adds a create molecule rule, but has not been implemented yet.
				@author Michael Sneddon
			*/
			bool addLocalFunctionReference(TemplateMolecule *t, string PointerName, int scope);


			/*!
				Call this (in a ReactionClass) to transform the array of MappingSets (one
				MappingSet per reactant in the correct position in the array, please!).
				@author Michael Sneddon
			*/
			string transform(MappingSet **mappingSets);
			// AS2023 - alternative call sig when tracking is enabled
			string transform(MappingSet **mappingSets, bool tracking);

			/*!
				Generates a blank MappingSet (blank in the sense that it is not mapped to
				any Molecules yet) from the list of Transformations.  This function is
				called by ReactantList and ReactantTree to populate the lists of MappingSets
				that are created at the beginning of a simulation.
				@author Michael Sneddon
			*/
			MappingSet *generateBlankMappingSet(unsigned int reactantIndex, unsigned int mappingSetId);


			/*!
				Returns the TemplateMolecule of a given reactant.  This function is primarily
				used for initial initializations of a ReactionClass.
				@author Michael Sneddon
			*/
			TemplateMolecule * getTemplateMolecule(unsigned int reactantIndex) const;

			/*!
				Get the number of reactants in the rule governed by this TransformationSet.  This
				function is really only used for initial initializations of a ReactionClass.
				@author Michael Sneddon
			*/
			unsigned int getNreactants() const { return n_reactants; };

			/*!
				Get the number of added Molecules in the rule governed by this TransformationSet.
				This function is really only used for initial initializations of a ReactionClass.
				@author JustinHogg
			*/
			unsigned int getNmappingSets() const { return n_reactants + n_addmol; };

			/*!
				 * Get/set the per-reaction molecularity check.
				 * This is distinct from System complex bookkeeping: when true, reject
				 * matches whose separate reactant patterns come from the same complex.
			 * @author JustinHogg
			 */
			bool getComplexBookkeeping() const { return complex_bookkeeping; };
			void setComplexBookkeeping( bool val ) { complex_bookkeeping = val; };
			unsigned int getNumProductPatterns() const { return n_product_patterns; };
			void setNumProductPatterns( unsigned int val ) { n_product_patterns = val; };

			/*!
				Marks a rule whose product patterns can never form: it writes two
				molecules in one product pattern, which says they end up in one complex,
				but they start in different reactants and no bond the rule adds joins
				them.  BioNetGen generates no reactions for such a rule, and
				checkMolecularity() refuses every firing of it.
			*/
			bool getProductsCannotForm() const { return productsCannotForm; };
			void setProductsCannotForm( bool val ) { productsCannotForm = val; };


			/*!
				This function sets up the actual array of Transformation objects for this TransformationSet
				and makes sure that no one adds additional Transformations once this TransformationSet is
				in use.  TransformationSets also do not allow you to do certain things (like add it
				to a ReactionClass) until the Set is finalized by a call to this function.
				@author Michael Sneddon
			*/
			void finalize();

			/*!
				Check whether or not the finalize() function has been called.
				@author Michael Sneddon
			*/
			bool isFinalized() const { return finalized; };

			/*!
				After selecting mappingSets, call this to check if the molecularity of the reactants
				is correct.  Returns true if molecularity is correct, false otherwise.  If complex
				bookkeeping is enabled, the reactant patterns must match distinct complexes, and
				every bond the rule deletes must leave its two molecules in different complexes
				if the rule writes "+" between them, or in one complex if it writes ".".
				Otherwise, we only check for collisions at the reaction center and cannot
				guarantee that molecularity is valid.
				@author JustinHogg
			*/
			bool checkMolecularity( MappingSet ** mappingSets );

			/*!
				From an array of MappingSet objects, this function populates the list of Molecules
				with all the Molecules that can be affected by this Transformation.  The traversalLimit
				parameters sets the depth at which the Molecules should be searched (starting at the
				original TemplateMolecules given in the initial vector of TemplateMolecules).  So giving
				a value of 1 will only give you the immediate reactant Molecules.  Setting this to two
				will explore down one level of bonds, and so on.
				@author Michael Sneddon
			*/
			bool getListOfProducts(MappingSet **mappingSets, list <Molecule *> &products,
					int traversalLimit, vector <unsigned int> *componentSizes = 0,
					bool *componentsTruncated = 0);

			/*!
				This is a companion to getListOfProducts. This is called after applying transformations and
				gathers all the newly added molecules.
				@author JustinHogg
			*/
			bool getListOfAddedMolecules(MappingSet **mappingSets, list <Molecule *> &products, int traversalLimit);

			/*!
				Called by reaction class to determine if the rate of a rule must be adjusted to
				account for a symmetric unbinding event.  Symmetry of the rule is checked when
				you add an unbinding transform.
				@author Michael Sneddon
			*/
			bool hasSymUnbindingTransform() const { return hasSymUnbinding; };
			bool hasTopologyChangingTransform() const { return topologyChanging; };
			/* Whether a firing can split or join complexes, or add molecules to or
			 * remove them from a complex. Bonds made or broken inside one complex
			 * that is required to stay connected do neither. */
			bool canChangeComplexMembership() const;
			bool hasMoveConnectedTransform() const;
			/* Whether a firing must pass product-side molecularity checks. */
			bool hasProductSideChecks() const { return hasProductSideCheck; };
			/* Whether this rule changes molecules it does not map: DeleteMolecules
			 * frees the sites the deleted molecule's partners were bound to, and
			 * MoveConnected carries the whole complex to another compartment. */
			bool changesUnmappedMolecules() const;

			/*!
				Called by reaction class to determine if the rate of a rule must be adjusted to
				account for a symmetric binding event.  Symmetry of the rule is checked when
				you add a binding transform.
				@author Michael Sneddon
			*/
			bool hasSymBindingTransform() const { return hasSymBinding; };

			/*!
				Returns the number of transformations that the template at reactantIndex given has.
				@author Michael Sneddon
			*/
			int getNumOfTransformations(int reactantIndex) const { return transformations[reactantIndex].size();};


			/*!
				Returns the transformation object at the given index for the given reactant position
				@author Michael Sneddon
			*/
			Transformation *getTransformation(int reactantIndex, int index) const { return transformations[reactantIndex].at(index); };

			/*
			 * Query the number of of addMoleculeTransforms in this set
			 */
			int getNumOfAddMoleculeTransforms() const { return addMoleculeTransformations.size(); };

			/*
			 * If AddMolecule is a population, returns a pointer to the population object,
			 *  otherwise returns null.  --Justin
			 */
			Molecule * getPopulationPointer( unsigned int r ) const;

			// New general method for handling system
			bool usingSymmetryFactor() const { return useSymmetryFactor; };
			double getSymmetryFactor() const { return symmetryFactor; };
			void   setSymmetryFactor(double val) { symmetryFactor = val; useSymmetryFactor = true; };

			/*!
				True if the rule does not transform reactant `reactantIndex` at all -- the
				pattern is pure context.  Must be called after finalize(), which is where
				this is decided; see the note there for why the transformation types alone
				cannot answer it afterwards.
				
			*/
			bool isPureContextReactant(unsigned int reactantIndex) const;

			/*!
				True if the rule deletes reactant `reactantIndex` as a whole species:
				a Delete with no DeleteMolecules keyword, which removes every
				molecule connected to the match.
			*/
			bool deletesWholeSpecies(unsigned int reactantIndex) const;

			// To get the connected reactions for each transformation
			bool checkConnection(ReactionClass * rxn);

			void addExcludeReactant(int reactantIndex, TemplateMolecule *pattern, const map<string, TemplateMolecule*>& parsedTemplates);
			void addIncludeReactant(int reactantIndex, TemplateMolecule *pattern, const map<string, TemplateMolecule*>& parsedTemplates);
			/* Copies the reactant filters (exclude_reactants / include_reactants) of
			 * another TransformationSet, renumbering reactants: a filter on reactant i
			 * of 'other' is added here on reactant newIndexOf[i].  Returns false if a
			 * filtered reactant has no counterpart (newIndexOf[i] < 0). */
			bool copyReactantFiltersFrom(const TransformationSet *other, const vector<int> &newIndexOf);
			bool hasReactantFilters() const { return !reactantFilters.empty(); }
			bool checkReactantFilters(int reactantIndex, Molecule *mol) const;

			void addExcludeProduct(int productIndex, int clauseId, TemplateMolecule *pattern,
					const map<string, TemplateMolecule*>& parsedTemplates,
					bool anchorIsAdded = false, int anchorAddIndex = -1,
					TemplateMolecule *anchorTemplate = 0);
			void addIncludeProduct(int productIndex, int clauseId, TemplateMolecule *pattern,
					const map<string, TemplateMolecule*>& parsedTemplates,
					bool anchorIsAdded = false, int anchorAddIndex = -1,
					TemplateMolecule *anchorTemplate = 0);
			bool hasProductFilters() const { return !productFilters.empty(); }
			bool checkProductFilters(MappingSet **mappingSets) const;

		protected:
			bool addBindingTransformImpl(TemplateMolecule *t1, string bSiteName1, TemplateMolecule *t2, string bSiteName2, bool isNewMolecule);

			/*!
				Used for error checking when setting up a TransformationSet.  This finds a TemplateMolecule
				in the TemplateMolecule vector given in the constructor and finds the reactant index under
				which it was found.  This makes sure a particular TemplateMolecule that you are trying to
				add a transformation to exists and does not exist in multiple places.
				@author Michael Sneddon
			*/
			int find(TemplateMolecule *t);

			/*!
				Helper method to check if two molecules remain connected through alternative paths
				when a set of bonds is removed. This is used to enforce product-side molecularity
				for unimolecular unbinding rules (Issue #48). The full set of bonds that the firing
				rule will delete is excluded at once, so multi-bond ring-opening dissociations are
				judged on the post-reaction graph rather than one bond in isolation.
				@param mol1 The molecule containing the binding site
				@param mol2 The bonded partner molecule
				@param excludedBonds The bonds to exclude, each recorded as both of its
				       (molecule, component-index) half-edges
				@param addedBonds Bonds the rule is about to create, each as the pair of
				       molecules it will join; they are walked as if already there
				@return true if mol1 can be reached from mol2 through alternative paths, false otherwise
				@author Fix for Issues #48 and #61
			*/
			bool canReachExcludingBonds(Molecule *mol1, Molecule *mol2,
				const std::vector< std::pair<Molecule *, int> > &excludedBonds,
				const std::vector< std::pair<Molecule *, Molecule *> > *addedBonds = 0);

			/*!
				Product-side molecularity.  Looks at the graph as the rule will leave
				it, with every bond and molecule it deletes gone and every bond it adds
				in place.  Returns false if two molecules the rule writes "+" between
				would still be connected, or two it writes "." between would not be.
			*/
			bool deletedBondsMatchProducts(MappingSet ** mappingSets);

			/*!
				The product-side test for a rule whose molecules are placed in its
				product patterns (addProductPlacement()), on the graph a firing leaves:
				excludedBonds gone, addedBonds in place.  One walk covers all the
				placed molecules in one connected piece, so k placed molecules take at
				most k - 1 walks.
			*/
			bool placedMoleculesMatchProducts(MappingSet ** mappingSets,
				const std::vector< std::pair<Molecule *, int> > &excludedBonds,
				const std::vector< std::pair<Molecule *, Molecule *> > &addedBonds);

			/*!	Remembers if the finalize function has been called	*/
			bool finalized;

			/*! Remember if we're tracking complexes. --Justin, 3Mar2011 */
			bool complex_bookkeeping;

			/*!	Keeps track of the number of reactants in the rule monitored by this TransformationSet	*/
			unsigned int n_reactants;

			/*!	Keeps track of the number of added molecules */
			unsigned int n_addmol;

			/*! Number of product patterns in this rule (RHS pattern count). */
			unsigned int n_product_patterns;

			/*!	The array of TemplateMolecules that represent the reactants */
			TemplateMolecule ** reactants;

			/*!	The array of TemplateMolecules that represent the added molecules.
			 *   Not sure if this will be used.  --Justin */
			TemplateMolecule ** addmol;

			/*!	A vector that holds the actual Transformation objects	*/
			vector <Transformation *> *transformations;

			/*! Precomputed phase-ordered transform entries built in finalize() so
			    transform() executes removals/unbindings before bindings and moves
			    regardless of reactant order (fixes issues #22 and #218). */
			struct ScheduledTransform {
				unsigned int reactantIndex;
				unsigned int transformIndex;
				Transformation *transform;
			};
			std::vector<ScheduledTransform> removeTransforms;
			std::vector<ScheduledTransform> preBindTransforms;
			std::vector<ScheduledTransform> bindTransforms;
			std::vector<ScheduledTransform> postBindTransforms;

			/*!	Reactant indices the rule does not transform, recorded by finalize()
			 *   before it appends a placeholder EMPTY transform to each of them	*/
			set <unsigned int> pureContextReactants;

			/*!	A vector that holds the addMolecule Transformations, because they are handled separately	*/
			vector <AddMoleculeTransform *> addMoleculeTransformations;

			/*!	A vector that holds the addSpecies Transformations, because they are handled separately	*/
			vector <AddSpeciesTransform *> addSpeciesTransformations;

			/*!	List to keep track of the molecules that we are going to delete when a transformation is applied	*/
			static list <Molecule *> deleteList;

			/*!	List to keep track of the molecules that we have to update as a result of a deletion	*/
			static list <Molecule *> updateAfterDeleteList;


			/*!	iterator for the deleteList and updateAfterDeleteList	*/
			static list <Molecule *>::iterator it;


			/*!	keeps track if this set has a symmetric unbinding reaction	*/
			bool hasSymUnbinding;

			/*!	keeps track if this set has a symmetric binding reaction	*/
			bool hasSymBinding;

			/*! Whether this rule can change molecular connectivity. */
			bool topologyChanging;
			bool changesComplexMembership;
			/* Unbindings whose two molecules must stay in one complex, and bonds
			 * the rule makes inside one reactant pattern; see
			 * canChangeComplexMembership(). */
			vector < pair <TemplateMolecule *, TemplateMolecule *> > keptConnectedUnbindings;
			vector < pair <TemplateMolecule *, TemplateMolecule *> > bondsWithinReactant;

			/*! Whether any bond this rule deletes has a product-side condition: its two
			    molecules must separate ("+") or must stay in one complex ("."). */
			bool hasProductSideCheck;
			bool checkTransportCompartmentTopology( MappingSet ** mappingSets ) const;
			bool hasMoveTransform;
			/*! Whether each bond the rule makes joins two molecules whose
			    compartments touch, with a moved molecule where movedTo puts it. */
			bool bondsJoinTouchingCompartments( MappingSet ** mappingSets,
					const std::unordered_map<Molecule *, Compartment *> *movedTo ) const;
			Compartment *bondEndCompartment( int r, int mappingIndex, MappingSet ** mappingSets,
					const std::unordered_map<Molecule *, Compartment *> *movedTo ) const;
			/*! Whether the rule makes a bond (see bondsJoinTouchingCompartments()). */
			bool hasBindingTransform;

			/*! Whether the rule's product patterns can never form; see setProductsCannotForm(). */
			bool productsCannotForm;

			/*! One molecule left behind by a molecule this rule deletes; see
			    addSurvivorOfDeletedMolecule(). */
			struct DeletedMoleculeLink {
				TemplateMolecule * survivor;
				unsigned int reactantIndex;   // which reactant the survivor is in
				unsigned int transformIndex;  // the empty transform that maps it
				int cluster;
				int productPattern;
			};
			std::vector< DeletedMoleculeLink > deletedMoleculeLinks;

			/*! A molecule placed in a product pattern; see addProductPlacement(). */
			struct ProductPlacement {
				unsigned int reactantIndex;   // which reactant the molecule is in
				unsigned int mappingIndex;    // the mapping that finds it
				int productPattern;
				int group;
			};
			std::vector< ProductPlacement > productPlacements;

			/*! Kept between calls of placedMoleculesMatchProducts(), so that it
			    allocates nothing once they have grown. */
			std::vector< Molecule * > placedMolecules;
			std::vector< int > placedWalk;
			std::vector< Molecule * > walkVisited;

			/*! are we using the new general method for symmetry handling	*/
			bool   useSymmetryFactor;
			double symmetryFactor;

			bool   check_collisions;
			vector < pair<int,int> >  collision_pairs;

			vector <ReactantFilter> reactantFilters;
			vector <ProductFilter> productFilters;

		private:
			void initCommon();

			int                      complex_id;
			unordered_set <int>      complex_ids;

			vector< pair <int,int> >::iterator  collision_pair_iter;
	};

}












#endif /*TRANSFORMATIONSET_HH_*/
