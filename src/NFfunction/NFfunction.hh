#ifndef NFFUNCTION_HH_
#define NFFUNCTION_HH_

#ifdef NFSIM_USE_EXPRTK
#include "nfsim_funcparser.h"
#else
#include "muParser/muParser.h"
#endif

#include "../NFcore/NFcore.hh"


using namespace std;

// Helper function for time-based function interpolation
double tfun_interpolate_value(
	const std::vector<double> &xs,
	const std::vector<double> &ys,
	const std::string &method,
	double x);

// Normalize BioNetGen's zero-argument time aliases to the parser variable
// bound to System::current_time.  Generic functions do not carry an explicit
// XML Time reference, so this keeps time() usable in their expressions.
std::string normalizeTimeExpression(const std::string &expression);
bool containsTimeExpression(const std::string &expression);

namespace NFcore {

	class System;
	class ReactionClass;
	class Observable;
	class Complex; // this seems superfluous, but won't compile without it --Justin

	//! Parses mathmatical functions that can be easily used anywhere
	/*!
	    Built from the muParser freeware package, this factory creates Parser objects
	    that can be used to evaluate arbitrary functions.  The function to evaluate
	    is given as a string (which can contain the given functions or constants below,
	    case sensitive) along with pointers to particular varables that exist.  The Parser,
	    when initialized, translates the string into bytecode that can be evaluated fast.
	    At runtime, the bytecode that was created can be evaluated and every time it is
	    evaluated, it uses the current value of the given pointers to variables.  Thus,
	    NFsim can use functions of arbitrary complexity for defining reaction rates
	    and parameters.

	    <b>Supported functions:</b>
	    <table border=0>
	    	<tr><td>name&nbsp&nbsp</td><td>n_args&nbsp&nbsp</td><td>description</td></tr>
	        <tr><td>sin</td><td>1</td><td>sine function (arg is in radians)</td></tr>
    		<tr><td>cos</td><td>1</td><td>cosine function</td></tr>
			<tr><td>tan</td><td>1</td><td>tangens function</td></tr>
			<tr><td>asin</td><td>1</td><td>arcus sine function</td></tr>
			<tr><td>acos</td><td>1</td><td>arcus cosine function</td></tr>
			<tr><td>atan</td><td>1</td><td>arcus tangens function</td></tr>
			<tr><td>sinh</td><td>1</td><td>hyperbolic sine function</td></tr>
			<tr><td>cosh</td><td>1</td><td>hyperbolic cosine</td></tr>
			<tr><td>tanh</td><td>1</td><td>hyperbolic tangens function</td></tr>
			<tr><td>asinh</td><td>1</td><td>hyperbolic arcus sine function</td></tr>
			<tr><td>acosh</td><td>1</td><td>hyperbolic arcus tangens function</td></tr>
			<tr><td>atanh</td><td>1</td><td>hyperbolic arcur tangens function</td></tr>
			<tr><td>log2</td><td>1</td><td>logarithm to the base 2</td></tr>
			<tr><td>log10</td><td>1</td><td>logarithm to the base 10</td></tr>
			<tr><td>log</td><td>1</td><td>logarithm to the base 10</td></tr>
			<tr><td>ln</td><td>1</td><td>logarithm to base e (2.71828...)</td></tr>
			<tr><td>exp</td><td>1</td><td>e raised to the power of x</td></tr>
			<tr><td>sqrt</td><td>1</td><td>square root of a value</td></tr>
			<tr><td>sign</td><td>1</td><td>sign function -1 if x<0; 1 if x>0</td></tr>
			<tr><td>rint</td><td>1</td><td>round to nearest integer</td></tr>
			<tr><td>abs</td><td>1</td><td>absolute value</td></tr>
			<tr><td>if</td><td>3</td><td>if ... then ... else ...</td></tr>
			<tr><td>min</td><td>var.</td><td>min of all arguments</td></tr>
	 		<tr><td>max</td><td>var.</td><td>max of all arguments</td></tr>
			<tr><td>sum</td><td>var.</td><td>sum of all arguments</td></tr>
			<tr><td>avg</td><td>var.</td><td>mean value of all arguments</td></tr>
		</table>

	    <b>Supported constants</b> (to a precision of at least 10^-8):
	    <table border=0>
	    	<tr><td>name&nbsp&nbsp</td><td>value&nbsp&nbsp</td><td>description</td></tr>
	        <tr><td>_PI</td><td>3.141...</td><td>you all know pi, right?</td></tr>
	        <tr><td>_e</td><td>2.718...</td><td>the base of natural logs</td></tr>
	        <tr><td>_Na</td><td>6.022...e23</td><td>Avogadro's number</td></tr>
	    </table>

	    For muParser documentation, see:
	    http://muparser.sourceforge.net/

	*/
	class FuncFactory {
		public:

			/*!
			    Use this function to create a new function parser that can operate on the given
			    variables.  The vectors should contain (in the same order) the variable names
			    and pointers to the actual variable values.  Do not use local variables or variables
			    that will be forgotten before the Parser is destroyed.  To evaluate functions, you can
			    either just call the Eval() function of the Parser object (as in p->Eval()), or, call
			    the Eval function of FuncFactory to do error checking (as in FuncFactory::Eval(p)).
			*/
			static mu::Parser * create(string function, vector <string> & variableNames, vector <double *> & variablePtrs);


			/*!
				Creates a function without any variables and without any functions defined. You will have
				to do that yourself.  But, this does add in any predefined constants we want, and that is
				why this function exists.
			*/
			static mu::Parser * create(bool throw_mock_exception = false);

			/*!
				Evaluates the given Parser object safely, meaning exceptions and errors are caught
				and program execution is terminated - if you have to do better than simple program
				termination, well than you can catch your own errors (see the muParser documenation).
			*/
			static double Eval(mu::Parser *p);

			/*!
				Runs a couple tests of the FuncFactory and the muParser functions to make sure everything
				is working as promised.  (To run this, use the arguements '-test mathFuncParser')
			*/
			static void test();

	};



	//! Defines functions to be used globally in a simulation.
	/*!
	    This small class is a small wrapper for the mu parser that allows the System
	    to keep track of functions that will be used throughout the course of the simulation.
	    These functions are only evaluated as needed to either output the value or
	    when recomputing the rate of some reaction.
	 */
	class GlobalFunction {

		public:
			/*!
				Creates a GlobalFunction with the given variables (which should be Observable objects
				that the System has) as well as a set of parameter values.  Note that creating a GlobalFunction
				does not initialize its parser.  The initialize, you have to call the prepareForSimulation() function
				which is currently handled by the System.
			*/
			GlobalFunction(const string& name,
					const string& funcExpression,
					vector <string> &varRefNames,
					vector <string> &varRefTypes,
					vector <string> &paramNames,
					System *s);

			/*!
				Deletes the GlobalFunction along with all of its associated variable and constant parameter information.
			*/
			~GlobalFunction();

			/*!
				This actually initializes the Function Parser so that it can be used.
			*/
			void prepareForSimulation(System *s);

			void updateParameters(System *s);



			/*!
				Simply gives the name of the function nicely (meaning something like func1()) for debugging / outputing.
			*/
			string getNiceName() const {return name+"()";};

			/*!
				Simply gives the name of the function only (without the open and close parentheses) .
			*/
			string getName() const {return name;};

			/*!
				For Debugging, prints out the details of the function including the defined variables and constant
				parameters as well as what the function currently evaluates to.
			*/
			void printDetails();
			void printDetails(System *s);


			/*!
				When a reaction uses this function, we have to keep track of it here so that
				we can notify it to update is propensity when this function changes...
			*/
			void attatchRxn(ReactionClass *r);


			int getNumOfVarRefs() const { return (int) n_varRefs; };
			string getVarRefName(int varRefIndex) const {
				return varRefNames[varRefIndex];
			}
			string getVarRefType(int varRefIndex) const {
				return varRefTypes[varRefIndex];
			}

			// AS-2021
			void fileUpdate();
			void fileUpdate(double counterOverride);
			double getCounterValue();
			void loadParamFile(const string& filePath);
			void enableFileDependency(const string& FilePath, const string& method="linear");
			void enableInlineDependency(const vector<double> &xs, const vector<double> &ys, const string& method="linear");
			void setInterpolationMethod(const string& method);
			void setCtrName(const string& name);
			void addCounterPointer(double *count);
			/* bngsim: the observable a table is counted by
			 * (Observable::addReferenceToGlobalFunction). */
			void setCounterObservable(Observable *o) { ctrObservable = o; }
			/* bngsim: flag the observables this function reads, and the one its
			 * table is counted by, as read by a local function, for a composite
			 * rate law that reads both (CompositeFunction::addTypeIMoleculeDependency). */
			void markObservablesReadByLocalFunction(System *s);
			void setCounterFromTime(System *s);
			void setCounterFromParameter(System *s, string paramName);
			void addSystemPointer(System *s);
			string getCtrType() const { return ctrType; }
			// The table's counter values, which are its breakpoints.
			const vector<double> &getTfunXs() const { return data.at(0); }
			bool fileFunc;
			// AS-2021

			/*!
				This is the actual Parser object that keeps track of the function and has references to all of its
				arguments.  It is publicly visible, so be careful with it!  Use this variable to evaluate the function.
				See the mu parser documentation and the FuncFactory class for details on how to use this.
			*/
			mu::Parser *p;

		protected:

			string name;
			string funcExpression;

			unsigned int n_varRefs;
			string *varRefNames;
			string *varRefTypes;

			unsigned int n_params;
			string *paramNames;

			// AS-2021
			string ctrType;
			string ctrName;
			System *sysPtr;
			int currInd;
			int dataLen;
			double *counter;
			Observable *ctrObservable = nullptr;  // bngsim
			vector <vector <double> > data;
			string filePath;
			string counterParamName;
			string interpolationMethod;
			// AS-2021
	};



	class FunctionReference
	{

		public:
			FunctionReference(string name, string expression, string referencedFuncName) {
				this->name = name;
				this->expression=expression;
				this->referencedFuncName=referencedFuncName;
			};
			~FunctionReference() {};

			string name;
			string expression;
			string referencedFuncName;

	};




	class StateCounter {
		public:
			StateCounter(string name, MoleculeType *mt, string stateName);
			~StateCounter();

			void add(Molecule *m);
			void reset() { value=0; };
			int getValue() const { return (int)value; };


			string name;
			MoleculeType *mt;
			int stateIndex;
			double value;
	};









	class LocalFunction {

		public:

			LocalFunction(System *s,
								string name,
								string originalExpression,
								string parsedExpression,
								vector <string> &args,
								vector <string> &varRefNames,
								vector <string> &varObservableNames,
								vector <Observable *> & varObservables,
								vector <int> &varRefScope,
								vector <string> paramNames);
			~LocalFunction();


			string getName() const;
			string getNiceName() const;
			string getExpression() const;
			string getParsedExpression() const;

			// set/get whether this evaluates on complex complex
			bool getEvaluateComplexScope() const;
			void setEvaluateComplexScope( bool val );

			void printDetails(System *s);

			void prepareForSimulation(System *s);


			double getValue(Molecule *m, int scope);
			double evaluateOn(Molecule *m, int scope);
			// True when this function reads a system observable outside its
			// argument. Such values must be refreshed when that observable moves.
			bool dependsOnGlobalObservable() const { return readsGlobalObservable; }
			/* bngsim: a composite rate law that reads this function beside a
			 * global function, or a table whose counter can change, caches a
			 * value that changes with them; refreshing this function refreshes
			 * that value (CompositeFunction::addTypeIMoleculeDependency). */
			void markDependsOnGlobalObservable() { readsGlobalObservable = true; }
			// Re-evaluate this function on every type-II molecule so cached
			// values follow any system observable they read.
			void refreshTypeIIValues();
			// evaluates a species-scoped local function on a connected component
			// that was already traversed by the caller
			double evaluateOn(Molecule *m, const list <Molecule *> &members);
			// this version evaluates local fcn on a complex with SPECIES scope
			double evaluateOn(Complex *c);


			void addTypeIMoleculeDependency(MoleculeType *mt);
			void updateParameters(System *s);

			static const int SPECIES = 0;
			static const int MOLECULE = 1;

			mu::Parser *p;
		protected:

			// this variable defaults to false. If we detect that a rule requires
			// this function to evaluate on a species scope at any time, this is set
			// to true.  Otherwise, this allows us to just say zero if a typeII local
			// function molecule requests to be evaluated over the species scope, because,
			// by golly, that is never needed.  Is that clear?
			bool isEverEvaluatedOnSpeciesScope;

			// true when at least one reference has global (-1) scope
			bool readsGlobalObservable;

			string name;
			string nicename;
			string originalExpression;
			string parsedExpression;

			System * system;

			unsigned int n_args;
			string *argNames;


			unsigned int n_params;
			string *paramNames;

			unsigned int n_varRefs;
			string *varRefNames;
			string *varObservableNames;
			int *varRefScope;
			Observable **varLocalObservables;


			static list <Molecule *> molList;
			static list <Molecule *>::iterator molIter;

			//Here we store back pointers into both type I and type II molecules
			//Remember that type I molecules must store the value of this function
			//locally so that it can be used in DOR reactions.  Type II molecules
			//do not have the local value explicitly, but local functions should still
			//know 'of' them in case of future speedups that might use this information
			int n_typeImolecules;
			MoleculeType ** typeI_mol;
			int * typeI_localFunctionIndex;
			int n_typeIImolecules;
			MoleculeType ** typeII_mol;
			int * typeII_localFunctionIndex;


	};



	class CompositeFunction {
			public:
				CompositeFunction(System *s,
						string name,
						string expression,
						vector <string> &functions,
						vector <string> & argNames,
						vector <string> &paramNames);
				~CompositeFunction();


				string getName() const {return name;};

				void updateParameters(System *s);

				void finalizeInitialization(System *s);

				void prepareForSimulation(System *s);


				void setGlobalObservableDependency(ReactionClass *r, System *s);

				double evaluateOn(Molecule **molList, int *scope, int *curReactantCounts, int n_reactants);

				void printDetails(System *s);

				int getNumOfArgs() const;
				string getArgName(int aIndex) const;
				/* The highest N of the reactant_N() counts the function reads, or 0. */
				int getNumOfReactantCounts() const { return n_reactantCounts; }

				/* argScope[a] is the scope (LocalFunction::SPECIES or MOLECULE) the
				 * rule reads argument a with. */
				void addTypeIMoleculeDependency(MoleculeType *mt, const int *argScope);
				/* bngsim: whether the value can change with no reaction on the
				 * molecule, as it reads a count through a global function or a
				 * table counter, here or in a function it calls. */
				bool readsChangingGlobal() const;
				/* bngsim: mark the local functions it reads, here and in the
				 * functions it calls with arguments, for the refresh; false if
				 * there are none. */
				bool markLocalFunctionsForRefresh();
				/* bngsim: mark the counts it reads outside its arguments, here and
				 * in the functions it calls, as read by a local function. */
				void markCountsReadForRefresh(System *s);
				/* bngsim: whether it reads a local function, here or in a
				 * function it calls with arguments, the calls that
				 * markLocalFunctionsForRefresh follows.  A function called with
				 * no arguments has no molecule to evaluate one on. */
				bool readsLocalFunction() const;
				/* bngsim: throw if a call chain from this function comes back to
				 * a function on it; path holds the functions above this one, and
				 * checked the functions whose calls are known to end. */
				void refuseCallCycle(vector <const CompositeFunction *> &path,
						set <const CompositeFunction *> &checked) const;

				// AS-2021
				void fileUpdate();
				double getCounterValue();
				void loadParamFile(const string& filePath);
				void enableFileDependency(const string& FilePath, const string& method="linear");
				void enableInlineDependency(const vector<double> &xs, const vector<double> &ys, const string& method="linear");
				void setInterpolationMethod(const string& method);
				void setCtrName(const string& name);
				/* bngsim: the observable a table is counted by
				 * (Observable::addReferenceToCompositeFunction). */
				void setCounterObservable(Observable *o) { ctrObservable = o; }
				void addCounterPointer(double *count);
				void addFunctionPointer(GlobalFunction *f);
				void setCounterFromTime(System *s);
				void setCounterFromParameter(System *s, string paramName);
				void addSystemPointer(System *s);
				// The table's counter values, which are its breakpoints.
				const vector<double> &getTfunXs() const { return data.at(0); }
				bool fileFunc;
				// AS-2021


			protected:

				string name;
				string originalExpression;
				string parsedExpression;


				unsigned int n_allFuncs;
				string * allFuncNames;


				unsigned int n_args;
				string * argNames;

				unsigned int n_params;
				string *paramNames;

				//here are the referenced global functions
				int n_gfs;
				string * gfNames;
				GlobalFunction ** gfs;
				double * gfValues;

				//referenced zero-argument composite functions
				int n_cfs;
				string * cfNames;
				CompositeFunction ** cfs;
				double * cfValues;

				//referenced argument-taking composite functions (e.g. f(x) calling g(x))
				struct RefComposite {
					CompositeFunction *cf;
					string refName;
					vector<int> scopes;
					double value;
				};
				vector<RefComposite> refCfs;

				//stores list of all local functions
				int n_lfs;
				string * lfNames;
				LocalFunction ** lfs;


				int n_reactantCounts;
				double * reactantCount;

				//stores list of all local functions and how they are referenced
				int n_refLfs;
				int *refLfInds;
				string *refLfRefNames;
				int *refLfScopes;
				double * refLfValues;

				mu::Parser *p;

				// AS-2021
				string ctrType;
				string ctrName;
				System *sysPtr;
				GlobalFunction *funcPtr;
				int currInd;
				int dataLen;
				double *counter;
				Observable *ctrObservable = nullptr;  // bngsim
				/* bngsim: set where this rate reads a count beside its local
				 * functions (addTypeIMoleculeDependency): evaluateOn then notes
				 * the value it takes (System::noteGlobalLocalFunctionEvaluated). */
				System *notesEvaluationTo = nullptr;
				vector <vector <double> > data;
				string filePath;
				string counterParamName;
				string interpolationMethod;
				// AS-2021
		};





}














#endif /*NFFUNCTION_HH_*/
