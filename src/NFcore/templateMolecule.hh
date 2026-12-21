
#ifndef TEMPLATEMOLECULE_HH_
#define TEMPLATEMOLECULE_HH_


#include "NFcore.hh"
#include <utility>
#include <unordered_set>

namespace NFcore
{

	class MoleculeType;
	class MapGenerator;
	class Molecule;
	class MappingSet;
	class ReactantContainer;
	class Compartment;

	struct PairHasher {
		template <class T1, class T2>
		std::size_t operator()(const std::pair<T1, T2>& p) const {
			return std::hash<T1>{}(p.first) ^ (std::hash<T2>{}(p.second) << 1);
		}
	};

	//!  Used for matching Molecule objects to the given pattern
	/*!
	    TemplateMolecules are regular expression like objects needed to identify specific
	    configurations of connected Molecules.  Individual TemplateMolecules are derived
	    from a particular MoleculeType and inherit their set of components from their parent
	    MoleculeType.  TemplateMolecules can be connected to other TemplateMolecules through
	    component bonds forming the regular expression pattern.  An individual Molecule matches
	    an individual TemplateMolecule if they are of the same MoleculeType and their
	    component bonds and state values match.  Any component state not explicitly specified
	    in a TemplateMolecule is treated as a wild-card and will always match the corresponding
	    component of a Molecule.  For more complex patterns, an entire connected set of Molecules
	    is matched to a connected set of TemplateMolecules through a recursive algorithm that
	    checks for graph isomorphism between the two sets.  The worst case performance of the
	    recursive matching algorithm is proportional to the number of connected TemplateMolecules
	    in the pattern.  However, the average performance is much better because a match is rejected
	    as soon as a single difference in component states or molecule connectivity is found.
        @author Michael Sneddon
	 */
	class TemplateMolecule {
	public:
		TemplateMolecule(MoleculeType * moleculeType);
		~TemplateMolecule();


		/* get functions */
		MoleculeType *getMoleculeType() const {return moleculeType;};
		string getMoleculeTypeName() const;

		int getN_symComps() const {return n_symComps; };
		int getN_symCompBonds() const {
			int symCompBondCounter=0;
			for(int i=0; i<n_symComps; i++) {
				if(symBondPartner[i]!=0) symCompBondCounter++;
			}
			return symCompBondCounter;
		}
		int getN_mapGenerators() const { return n_mapGenerators; }
		MapGenerator * getMapGenerator(int i) const { return mapGenerators[i]; }
		/* true if one of this template's map generators is for something the
		   rule does to the molecule: not a tag (a local-function reference),
		   and not context (a molecule the rule leaves as it is, see
		   Transformation::isContext()) */
		bool hasChangeMapGenerator() const;
		/* true if one of this template's map generators is not context */
		bool hasNonContextMapGenerator() const;
		int getN_connectedTo() const { return n_connectedTo; };

		/* functions that allow you to set constraints */
		void addEmptyComponent(const string& cName);
		void addBoundComponent(const string& cName);
		void addComponentConstraint(const string& cName, const string& stateName);
		void addComponentConstraint(const string& cName, int stateValue);
		void addComponentExclusion(const string& cName, const string& stateName);
		void addComponentExclusion(const string& cName, int stateValue);
		void addBondExclusion(const string& cName, MoleculeType *partnerType,
				const string& partnerCompName,
				const vector<pair<string, string> >& partnerStates = vector<pair<string, string> >(),
				Compartment *partnerCompartment = 0);
		void addBond(string thisBsiteName,TemplateMolecule *t2, string bSiteName2);

		/* Methods for adding a disjoint component to a template pattern
		 *  e.g.  X.Y
		 */
		void addConnectedTo(TemplateMolecule *t2, int otherConToIndex);
		void addConnectedTo(TemplateMolecule *t2, int otherConToIndex,bool otherHasRxnCenter);
		void clearConnectedTo();


		/* functions that allow you to set constraints for symmetric sites */
		const static int EMPTY=0;
		const static int OCCUPIED=1;
		const static int NO_CONSTRAINT=-1;
		void addSymCompConstraint(string cName, string uniqueId,
				int bondState,int stateConstraint);
		void addSymBond(string thisBsiteName, string thisCompId,
				TemplateMolecule *t2, string bSiteName2);

		/* static function for binding two templates together */
		static void bind(TemplateMolecule *t1, string bSiteName1, string compId1,
				TemplateMolecule *t2, string bSiteName2, string compId2);

		/* functions that provide mapping capabilities */
		void addMapGenerator(MapGenerator *mg);

		/* functions that are needed to perform TemplateMolecule operations */
		bool contains(TemplateMolecule *tempMol);

		const static bool FIND_ALL = false;
		const static bool SKIP_CONNECTED_TO = true;
		static void traverse(TemplateMolecule *tempMol, vector <TemplateMolecule *> &tmList, bool skipConnectedTo);

		/* searches the list of template molecules and identifies the number of disjoint
		   sets, and also returns the mapping onto those sets*/
		static int getNumDisjointSets(vector < TemplateMolecule * > &tMolecules,
				vector <vector <TemplateMolecule *> > &sets,
				vector <int> &uniqueSetId);

		/* functions that are needed to match to a molecule instance */
		bool compare(Molecule *m);
		bool compare(Molecule *m, ReactantContainer *rc, MappingSet *ms,bool holdMolClearToEnd=false,vector<MappingSet*>* v = 0);
		bool compareImpl(Molecule *m, ReactantContainer *rc, MappingSet *ms, bool holdMolClearToEnd, vector<MappingSet*> *symmetricMappingSet);
		bool compareProfiled(Molecule *m, ReactantContainer *rc, MappingSet *ms, bool holdMolClearToEnd, vector<MappingSet*> *symmetricMappingSet);

		/* Maps the pattern headed by this template onto m in every way that
		   differs in what the rule changes, pushing one MappingSet per match
		   onto rc and listing them in matches.  Returns false if m does not
		   match.  findSymCompForks() must have been called on the pattern. */
		bool compareAll(Molecule *m, ReactantContainer *rc, vector<MappingSet*> &matches);

		/* Counts all embeddings of this pattern rooted at m.  For a single
		   connected pattern this is 0 or 1; for a pattern with disconnected
		   parts (connectedTo edges) it counts every injective assignment of
		   the remaining bonded components in m's complex (#197). */
		int countMatches(Molecule *m, const list<Molecule *> *knownComplexMembers = nullptr);
		/* bngsim: countMatches()'s embeddings of patternComponents from
		   compIdx on among mols, the molecules of m's complex. */
		int countComponentEmbeddings(size_t compIdx, const list<Molecule *> &mols);
		static bool matchPatternComponent(const vector<TemplateMolecule *> &comp,
				Molecule *startMol, vector<Molecule *> &claimed);

		/* Records, for each symmetric component bonded in the pattern,
		   whether the templates beyond it hold a map generator other than
		   context, a tag included, so that compareAll() has to try each site
		   it can map to. */
		void findSymCompForks();
		/* true if findSymCompForks() found such a component on this template */
		bool mayFork() const;
		void clear();
		void clearTemplateOnly();
		bool tryToMap(Molecule *toMap, string toMapComponent,
				Molecule *mappedFrom, string mappedFromComponent);
		bool isSymMapValid();

		/* Function to test whether two Template molecules match or compatible with each other.
		 * This is useful for testing if the reactants and products of a fired reaction will affect
		 * the reactants for another reaction
		 * @author: Arvind Rasi Subramaniam
		 */
		bool isTemplateCompatible(TemplateMolecule* tm);

		/* Component-overlap gate for -connect inference (ruleworld/nfsim#107).
		 * isTemplateCompatible() reports true when the two templates constrain
		 * disjoint component sets, which over-connects rules that share a
		 * molecule type but touch unrelated sites. This reports whether the two
		 * templates additionally share at least one explicitly specified
		 * component on the same molecule type, so connectivity inference can
		 * prune those pairs (mirroring the component check in
		 * TransformationSet::checkConnection). A template constraining no
		 * components, or one using symmetric sites (which expand to whole
		 * equivalency classes), is treated as overlapping conservatively.
		 */
		bool sharesSpecifiedComponentWith(TemplateMolecule* tm);

		/* True iff both templates are single-molecule patterns with no bonds,
		 * no symmetric components, and no disjoint parts, and impose the exact
		 * same molecule-type, compartment, bond-state, and component-state
		 * constraints — guaranteeing at most one mapping per molecule and
		 * identical matched molecule sets.
		 */
		bool hasIdenticalSingleMoleculePattern(const TemplateMolecule *other) const;


		//////////////////////////////////////////////////////////////////////////////////////////////
		//returns false if they are not symmetric, or true if they are
		static bool checkSymmetry(TemplateMolecule *tm1, TemplateMolecule *tm2, string bSite1, string bSite2);
		static bool checkSymmetryAroundBond(TemplateMolecule *tm1, TemplateMolecule *tm2, string bSite1, string bSite2);



        /* functions that handle output for debugging and error messages */
		void printErrorAndExit(string message);
		void printDetails();
		void printDetails(ostream &o);


		string getPatternString();
		void printPattern();
		void printPattern(ostream &o);

		// To get and set mapped reactant or product templatemolecule
		// Arvind Rasi Subramaniam
		void setMappedPartner(TemplateMolecule * tm) {mappedTm = tm;};
		TemplateMolecule * getMappedPartner() {return mappedTm;};

		bool isMoleculeTypeAndComponentPresent(MoleculeType * mt, int cIndex);
		
		/* Compartment constraints for cBNGL */
		Compartment* getCompartment() const { return compartment; }
		void setCompartment(Compartment* comp) { compartment = comp; }
		Compartment* getSpeciesCompartment() const { return speciesCompartment; }
		void setSpeciesCompartment(Compartment* comp) { speciesCompartment = comp; }
		string getCompartmentId() const;

	protected:

		// Helper functions for comparing a template molecule to a regular molecule
		bool checkBasicComponents(Molecule *m);
		bool matchesBondExclusions(Molecule *m) const;
		bool checkBonds(Molecule *m, ReactantContainer *rc, MappingSet *ms, bool holdMolClearToEnd);
		bool checkSymmetricComponents(Molecule *m, ReactantContainer *rc, MappingSet *ms, bool holdMolClearToEnd, vector<MappingSet*> *symmetricMappingSet);
		bool isSymBondCandidate(Molecule *m, int c, int site);
		void mapMolecule(Molecule *m, MappingSet *ms, vector<MappingSet*> *symmetricMappingSet);
		bool checkConnectedMolecules(Molecule *m, ReactantContainer *rc, MappingSet *ms, bool holdMolClearToEnd, bool head);

		static int TotalTemplateMoleculeCount;

		MoleculeType *moleculeType;
		int uniqueTemplateID;

		// Handling of transformations
		int n_mapGenerators;
		MapGenerator **mapGenerators;


		///////////////////////////////
		////  There are two classes of things we have to match that must
		////  be handled separately...
		////  1) unique components
		////  2) symmetric components


		// Which of the unique components must be empty (no bonds)
		int n_emptyComps;
		int *emptyComps; 

		// Which of the unique components must be occupied (bonded to something, something
		// that is not specified)
		int n_occupiedComps;
		int *occupiedComps;

		// State value constraints
		int n_compStateConstraint;
		int *compStateConstraint_Comp; //index of the constrained component
		int *compStateConstraint_Constraint; //the constrained value

		// State value exclusions (state != exclusion)
		int n_compStateExclusion;
		int *compStateExclusion_Comp;
		int *compStateExclusion_Exclusion;

		// Bond exclusions: site must NOT be bonded to a matching partner
		struct BondExclusion {
			int compIndex;
			MoleculeType *partnerType;
			int partnerCompIndex;
			int partnerEqClass;
			vector<pair<int, int> > partnerStates;
			Compartment *partnerCompartment;
		};
		vector<BondExclusion> bondExclusions;

		// The set of connections that a particular site is connected to
		int n_bonds;
		int *bondComp;
		string *bondCompName;
		TemplateMolecule **bondPartner;
		string *bondPartnerCompName; //used if nonsymmetric bond is connected to partner symmetric site
		int *bondPartnerCompIndex; //used if nonsymmetric bond is connected to partner nonsymmetric site else =-1
		bool *hasVisitedBond;


		//This stores disjoint sets, in other words, this Template is
		//connected to some other Template via .. the dot operator "."
		int n_connectedTo;
		TemplateMolecule ** connectedTo;
		/* bngsim: how countMatches() counts the pattern this template heads,
		   worked out on its first call: -1 until then, 0 with compare(), 1 by
		   embedding each of patternComponents in turn.  A pattern is complete
		   before an observable counts with it; clearConnectedTo() forgets the
		   answer.  patternClaimedScratch holds, per component, the molecules
		   its embedding claims. */
		signed char patternHasConnectedTo;
		vector<vector<TemplateMolecule *> > patternComponents;
		vector<vector<Molecule *> > patternClaimedScratch;
		bool *hasTraversedDownConnectedTo;
		int *otherTemplateConnectedToIndex;
		bool *connectedToHasRxnCenter;


		//////////  Handling symmetric components
		int n_symComps;
		string *symCompName;
		string *symCompUniqueId; //Used to match up a particular component when creating bonds
		int *symCompStateConstraint;
		int *symCompBoundState;  //either Empty (0), Occupied (1), or No constraint(2)
		TemplateMolecule **symBondPartner; //the bound template, if this component is bound
		string *symBondPartnerCompName;
		int *symBondPartnerCompIndex;
		vector < vector <int> > canBeMappedTo; //might want to change this to a 2d array for memory/speed?
		bool *hasTraversedDownSym;
		vector <bool> symCompMayFork; //see findSymCompForks()

		//Used when matching to a given molecule
		int n_totalComps;
		bool *isSymCompMapped;
		bool *compIsAlwaysMapped;

		Molecule *matchMolecule;
		bool hasVisitedThis;


		//For depth first traversals on a template molecule
		static queue <TemplateMolecule *> q;
		static queue <int> d;
		static vector <TemplateMolecule *>::iterator tmVecIter;
		static list <TemplateMolecule *>::iterator tmIter;

		// Variables added to support iteration limits in disjoint pattern matching.
		static int s_disjointIterCount;
		static const int MAX_DISJOINT_ITER = 100000;
		static bool s_inDisjointMatch;
		static std::unordered_set<std::pair<TemplateMolecule*, Molecule*>, PairHasher> s_failedMatchCache;
		static bool s_skipConnectedTo;
		static vector<Molecule *> *s_componentClaimedMols;

		// The choices compareAll() steps through: a decision is a symmetric
		// component whose bonded molecule could be any of several, each giving
		// a different match.  For each decision of the current run, in the order
		// they are reached, s_matchingCandidates lists the candidate sites whose
		// partner matches (by their order among the candidates), s_choice the
		// one picked from that list and s_nChoices its length.
		static bool s_enumerating;
		static vector <int> s_choice;
		static vector <int> s_nChoices;
		static vector < vector <int> > s_matchingCandidates;
		static unsigned int s_nextDecision;
		static bool s_choiceFailed;

		// For tracking the reactant or product that this TemplateMolecule is
		// transformed into
		TemplateMolecule * mappedTm;

		/* Compartment for cBNGL spatial models */
		Compartment *compartment;
		Compartment *speciesCompartment;

	};

}


#endif
