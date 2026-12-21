/*
 * observable.hh
 *
 *  Created on: May 26, 2009
 *      Author: msneddon
 */

#ifndef OBSERVABLE_HH_
#define OBSERVABLE_HH_

#include "NFcore.hh"

namespace NFcore
{

	class ReactionClass;
	class Molecule;
	class TemplateMolecule;
	class Complex;
	// AS-2021
	class GlobalFunction;
	class CompositeFunction;
	// AS-2021

	//!  Tracks the counts of predefined observables in the simulation.
	/*!
	    Observables keep track of the counts of specific Molecule configurations
	    in the system.  Observables use TemplateMolecules to determine if a Molecule
	    configuration should be counted as an Observable.  Users have the choice of
	    computing Observables on the fly so that they are incrementally updated after
	    each event or recomputing all Observables before each output step.
        @author Michael Sneddon
	 */
	class Observable
	{
		public:

//			/*!
//				Constructor that creates a basic Observable which monitors the
//				given TemplateMolecule and can be referenced via the alias name
//			*/
//			Observable(string aliasName, TemplateMolecule * templateMolecule);
//
//			/*!
//				 Deconstructor that doesn't do too much.  It doesn't free the memory
//				 associated with the TemplateMolecule because the MoleculeType class
//				 handles that.
//			 */
//			~Observable();
//
//
//			bool isObservable(Molecule * m) const;
//			void add();
//			void subtract();
//
//
//			void clear() { count=0; };
//			void straightAdd() {count++;};
//
//			/* methods used to get observable information */
//			unsigned long int getCount() const {return (unsigned long int) count;};
//			string getAliasName() const { return aliasName; };
//
//			void addReferenceToMyself(mu::Parser * p);
//			void addReferenceToMyself(string referenceName, mu::Parser * p);
//
//
//			void addDependentRxn(ReactionClass *r);
//
//			TemplateMolecule * getTemplateMolecule() const { return templateMolecule; };



			/////////////////////////

			Observable(string name);
			virtual ~Observable();

			virtual Observable * clone()=0;



			void add();
			void straightAdd();
			void subtract();
			void straightSubtract();
			void clear() { count=0; };

			/* add multiple new matches, all at once. useful for counter updates --justin */
			void add( int n_matches );
			void straightAdd( int n_matches );
			/* remove multiple new matches, all at once. useful for counter updates --justin */
			void subtract( int n_matches );
			void straightSubtract( int n_matches );

			int getCount() const { return (int)count; };
			/* bngsim: whether a local function reads this count outside its
			 * argument, or through a composite rate law that reads it beside a
			 * global function or table (System::refreshDirtyGlobalLocalFunctions). */
			bool isReadByLocalFunction() const { return readByLocalFunction; }
			void markReadByLocalFunction() { readByLocalFunction = true; }
			string getName() const { return obsName; };
			int getType() const { return type; };

			// Observables that belong to a System report count changes there so
			// local functions reading them can refresh their cached values.
			void setSystem(System *s) { system = s; }

			void getTemplateMoleculeList(int &n_templates, TemplateMolecule **&tmList);

			void addReferenceToMyself(mu::Parser *p);
			void addReferenceToMyself(string referenceName, mu::Parser *p);
			void addDependentRxn(ReactionClass *r);
			
			// AS-2021
			void addReferenceToGlobalFunction(GlobalFunction *f);
			void addReferenceToCompositeFunction(CompositeFunction *f);
			// AS-2021

			virtual int isObservable(Molecule *m) const = 0;
			virtual int isObservable(Complex *c) const = 0;

			// True if the observable is counted per complex, with
			// isObservable(Complex *), when a complex changes. The System
			// keeps these with its Species observables, and they need
			// complex bookkeeping.
			virtual bool countsPerComplex() const { return type==SPECIES; }


			//Indentifiers
			static const int NO_RELATION = -1;
			static const int EQUALS = 0;
			static const int NOT_EQUALS = 1;
			static const int GREATER_THAN = 2;
			static const int LESS_THAN = 3;
			static const int GREATOR_OR_EQUAL_TO = 4;
			static const int LESS_THAN_OR_EQUAL_TO = 5;


			static const int NO_TYPE = 0;
			static const int MOLECULES = 1;
			static const int SPECIES = 2;


		protected:
			//string obsName;   /* The name that will be output for this observable */
			//TemplateMolecule * templateMolecule; /* The template molecule which represents what we want to observe */
			//double count; /* the number of molecules that match this observable, its a double so that functions can use it (as a reference) */

			//vector <ReactionClass *> dependentRxns;/* signifies that some reaction's propensity depends on this observable */
			//vector <ReactionClass *>::iterator rxnIter;


			/////////////////////////////////
			string obsName;
			int type;
			double count;
			System *system;
			/* bngsim: only a change to such a count can change a local
			 * function's cached value. A count only a global function reads
			 * changes no local function's value unless a composite reads both. */
			bool readByLocalFunction;


			int n_templates;
			TemplateMolecule ** templateMolecules;

			int n_dependentRxns;
			ReactionClass ** dependentRxns;

			void updateDependentReactions();

	};


	// NOTE: class updated to count populations as well as particles.
	//  --Justin, 4Mar2011
	class MoleculesObservable : public Observable
	{
		public:
			MoleculesObservable(string name, TemplateMolecule *tm);
			MoleculesObservable(string name, vector <TemplateMolecule *> &tmList);
			MoleculesObservable(string name, vector <TemplateMolecule *> &tmList, vector <string> &stochRelation, vector <int> &stochQuantity);

			virtual ~MoleculesObservable();

			virtual Observable * clone();

			virtual int isObservable(Molecule *m) const;
			virtual int isObservable(Complex *c) const;

			// Marks the templates read from a {MatchOnce} pattern, one flag
			// per template. Such a pattern is read as a single template, and
			// counts a complex at most once (issue #163).
			void setMatchOnce(const vector <bool> &matchOncePerTemplate);
			virtual bool countsPerComplex() const { return hasMatchOncePattern; }

			// Matches in a complex with these members: each template counts
			// every member it matches, except that a {MatchOnce} template
			// counts the complex once if it matches any member.
			int countMatches(const list <Molecule *> &members) const;


		protected:
			// information for processing stochiometric observables
			int *relation;
			int *quantity;
			bool hasStoichiometricConstraints;

			bool *matchOnce;
			bool hasMatchOncePattern;

	};


	// NOTE: class updated to count populations as well as particles.
	//  --Justin, 4Mar2011
	class SpeciesObservable : public Observable
	{
		public:
			SpeciesObservable(string name, vector <TemplateMolecule *> &tmList, vector <string> &stochRelation, vector <int> &stochQuantity);

			virtual ~SpeciesObservable();

			virtual Observable * clone();

			virtual int isObservable(Molecule *m) const;
			virtual int isObservable(Complex *c) const;

			/* The pattern each template comes from.  A pattern with a count
			 * condition has one template per way of matching its equivalent
			 * sites; the condition is tested on the matches of all of them. */
			void setTermGroupIds(const vector <int> &ids) { termGroupIds = ids; }

		protected:

			// information for processing stochiometric observables
			int *relation;
			int *quantity;
			vector <int> termGroupIds;





	};



}



#endif /* OBSERVABLE_HH_ */
