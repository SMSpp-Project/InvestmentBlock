/*--------------------------------------------------------------------------*/
/*----------------------- File InvestmentFunction.h ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class InvestmentFunction, which derives from both
 * C05Function and Block. It represents a function that can compute the value
 * of an investment in a set of assets.
 *
 * \author Rafael Durbano Lobato \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Rafael Durbano Lobato
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __InvestmentFunction
#define __InvestmentFunction
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <functional>

#include "AbstractPath.h"

#include "Block.h"

#include "C05Function.h"

#include "CDASolver.h"

/*--------------------------------------------------------------------------*/
/*--------------------------- NAMESPACE ------------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{
 class BlockSolverConfig;      // forward declaration of BlockSolverConfig

/*--------------------------------------------------------------------------*/
/*------------------------------- CLASSES ----------------------------------*/
/*--------------------------------------------------------------------------*/
/** @defgroup InvestmentFun_CLASSES Classes in InvestmentFunction.h
 *  @{ */

/*--------------------------------------------------------------------------*/
/*----------------------- CLASS InvestmentFunction -------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// a C05Function giving the cost of an investment in a set of assets
/** An InvestmentFunction is a C05Function that gives the cost of an
 * investment in a set of assets of an energy system, i.e., the cost of the
 * investment plus the operational cost of the system with the capacities
 * that result from it. InvestmentFunction derives from *both* C05Function
 * and Block, and the operational problem is its inner Block. Its main
 * ingredients are the following.
 *
 * - Its active ColVariable are the investments that can be made in certain
 *   assets, where the i-th one is the investment in the i-th asset. An asset
 *   is either a UnitBlock of the UCBlock where the investment takes place,
 *   identified by its index there, or a line of its network, identified by
 *   its index in the NetworkData [see serialize()].
 *
 * - The inner Block is the operational problem. It is either a UCBlock, or
 *   a Block made of UCBlock, such as a TwoStageStochasticBlock whose
 *   scenarios (more precisely, the leaves of its tree of scenarios) are
 *   UCBlock [see find_pieces()], or a multi-stage Block (say, an
 *   SDDPBlock) whose stages are UCBlock inside the Function of the
 *   Objective of a Block of each stage. The same investment is written into
 *   each of these UCBlock, hence it is the same for all the scenarios and
 *   all the stages.
 *
 * - Its value is the sum of the cost of the investment, a piecewise-linear
 *   function of the active ColVariable, and of the value of the operational
 *   problem, which the Solver of the inner Block gives once the investment
 *   has been written into it.
 *
 * Formally, let \f$ x \in \mathbb{R}^m \f$ be the vector of the investments,
 * one per asset. Let also \f$ \bar x_i \f$ be the
 * quantity of the i-th asset that is already installed, and \f$ c_i \f$ and
 * \f$ d_i \f$ the costs of investing and of disinvesting one unit of it
 * ("InstalledQuantity", "Cost" and "DisinvestmentCost" in serialize()). With
 * these data, the InvestmentFunction is
 * \f[
 *   \mathcal{F}( x ) = \sum_{ i = 1 }^m \bigl( \, c_i \, ( x_i - \bar x_i
 *     )^+ + d_i \, ( \bar x_i - x_i )^+ \, \bigr) + Q( x ) \; , \tag{1}
 * \f]
 * where \f$ ( a )^+ = \max \{ a , 0 \} \f$ and \f$ Q( x ) \f$ is the value of
 * the operational problem with the investment \f$ x \f$, as follows.
 * What an investment means is not known here: each asset names, in the
 * instance, the method of the methods factory that writes \f$ x_i \f$ into
 * the inner Block and the one that reads back the derivative of its value
 * with respect to it [see "AssetSetter" in serialize()], both called on the
 * UCBlock at the root of each UCBlock of the inner Block, which hands the
 * value on to the unit or to the lines [see UCBlock::resize_unit()]. The
 * methods that UCBlock registers write \f$ x_i \f$ either as the number of
 * copies of a UnitBlock [see UnitBlock::replicate() and UCBlock::replicate()]
 * or as the kappa constant of a unit or of a line, which multiplies its
 * capacity data [see UCBlock::resize_unit() and UCBlock::resize_line()]. An
 * instance that does not name the methods gets UCBlock::replicate for a unit
 * whose class does not register "<class>::resize", as a ThermalUnitBlock or
 * a NuclearUnitBlock, UCBlock::resize_unit for every other unit and
 * UCBlock::resize_line for every line. A line can be an asset only of a
 * NetworkBlock whose class registers "<class>::resize": with any other
 * NetworkBlock, writing the investment fails, and compute() returns kError
 * with the value \f$ +\infty \f$ (\f$ -\infty \f$ for a maximization).
 *
 * In both cases \f$ x_i \f$ multiplies the capacity of the asset as a whole,
 * the installed one included. The capacity data of the UnitBlock or of the
 * line are those of one unit of the asset; for a kappa constant they are its
 * maximum capacity times the profile of its availability (e.g., the maximum
 * power of an intermittent unit is the installable capacity times the load
 * factor at each instant). Only the part \f$ x_i - \bar x_i \f$ is charged in
 * (1). Thus, \f$ x_i \in [ 0 , 1 ] \f$ is the fraction of the maximum
 * capacity that is installed if the upper bound of the active ColVariable is
 * 1, while \f$ x_i \in \{ 0 , 1 , \ldots , U_i \} \f$ is the number of copies
 * of a unit if the ColVariable is integer with upper bound \f$ U_i \f$ (the
 * maximum number of units). The bounds and the integrality are those of the
 * InvestmentBlock ("LowerBound", "UpperBound" and "Integer" there), which by
 * default leaves the ColVariable continuous and unbounded, and therefore the
 * bounds (at least the lower one) usually have to be given in the data. Note
 * that the cost of the investment is the piecewise-linear function in (1) of
 * the new capacity, with a kink at the installed quantity, and an asset can
 * also be reduced, at the price \f$ d_i \f$; with \f$ \bar x_i = 0 \f$ (the
 * default) and \f$ x_i \ge 0 \f$, it is the linear cost \f$ c_i x_i \f$.
 *
 * The operational cost \f$ Q( x ) \f$ is the value that the (first) Solver
 * registered to the inner Block gives once the investment has been written
 * into it, i.e., what the Solver returns as the value of its solution (cf.
 * Solver::get_var_value()), whatever the Solver is. Hence, it is the
 * optimal value of the unit commitment problem if the Solver solves it
 * exactly, and the optimal value of its continuous relaxation if the Solver
 * solves that. If the Solver is a LagrangianDualSolver, \f$ Q( x ) \f$ is
 * the value of the Lagrangian Dual, i.e., a lower bound on the optimal
 * value, which (if the Objective of each unit is linear) is equal to that
 * of the problem in which the feasible set of each unit is replaced by its
 * convex hull. Precisely:
 *
 * - with a UCBlock, \f$ Q( x ) \f$ is the value given by its Solver;
 *
 * - with a TwoStageStochasticBlock, it is the value given by the Solver of
 *   the TwoStageStochasticBlock, i.e., the expected operational cost over
 *   its scenarios (whose probabilities are the weights of the Objective of
 *   their UCBlock [see Block::get_objective_weight()]);
 *
 * - with a Solver whose result is the mean of the solutions of \f$ N \f$
 *   problems [see ThinComputeInterface::eEverySolution], as the
 *   SDDPSimulationSolver of an SDDPBlock, which trains a policy and
 *   simulates it on each of the \f$ N \f$ scenarios, \f$ Q( x ) \f$ is that
 *   mean \f$ \frac{1}{N} \sum_{ k = 1 }^N Q^k( x ) \f$; for a policy, it is
 *   an unbiased statistical estimate of its expected operational cost,
 *   which for a minimization is not below the optimal one, and it differs
 *   from the lower bound given by the cuts.
 *
 * If intComputeLinearization is nonzero (the default), compute() also gives a
 * linearization of \f$ \mathcal{F} \f$ at \f$ x \f$. Its coefficients are the
 * derivative of the cost of the investment (\f$ c_i \f$ if
 * \f$ x_i > \bar x_i \f$, and \f$ - d_i \f$ otherwise, which is a subgradient
 * at the kink if \f$ c_i + d_i \ge 0 \f$) plus a linearization of \f$ Q \f$.
 * The latter is what the getters named by the assets give [see
 * "AssetLinearization" in serialize()]. Those that UCBlock registers read it
 * from the dual values that the Solver writes in the inner Block [see
 * RowConstraint::get_dual()]: for the number of copies of a unit as
 * UCBlock::get_replicate_linearization() says, for the kappa constant of a
 * line as DCNetworkBlock::get_resize_linearization() and
 * OTSNetworkBlock::get_resize_linearization() say, and for that of a unit as
 * BatteryUnitBlock::get_kappa_linearization() and
 * IntermittentUnitBlock::get_kappa_linearization() say. A getter that has no
 * derivative to give, as for an asset that has a design variable of its own,
 * throws, and compute() then returns kError, with no linearization. With a
 * TwoStageStochasticBlock these coefficients are summed over the UCBlock of
 * its scenarios (since the probabilities are in their dual values), and with
 * a Solver giving several solutions they are averaged over them as the
 * value is.
 *
 * If the inner Block is solved as a convex problem (its continuous
 * relaxation, or its Lagrangian Dual by a LagrangianDualSolver), \f$ Q \f$
 * is convex in each asset and these coefficients are subgradients of it: in
 * a kappa constant because it enters right-hand sides only (for a battery
 * with binary variables, in its continuous relaxation after a change of
 * variable [see BatteryUnitBlock::get_kappa_linearization()]), and in a
 * number of copies as in a perspective [see UnitBlock::replicate()], also
 * where the unit has no copies and the getter solves a copy of it against
 * the dual values. The copies of a scaled unit are exact for the convexified
 * problem, while for the unit commitment problem they are a restriction,
 * since all the copies of a unit take the same decisions. If the inner Block
 * is solved as a mixed-integer problem, \f$ Q \f$ is typically not convex
 * and the linearization may not be a subgradient. With a Solver that
 * simulates a policy the linearization is the mean of those of the
 * simulations, a subgradient of the mean of their values for the current
 * policy rather than of the expected cost. The cost of the investment in (1)
 * is convex if and only if \f$ c_i + d_i \ge 0 \f$ for all \f$ i \f$. Thus,
 * \f$ \mathcal{F} \f$ is convex if this holds and \f$ Q \f$ is convex;
 * is_convex() checks the former, while the latter depends on the Solver of
 * the inner Block and cannot be checked. The domain of \f$ \mathcal{F} \f$ is
 * given by the bounds and the linear constraints of the InvestmentBlock. If
 * \f$ x \f$ violates the latter, compute() gives the value \f$ +\infty \f$
 * (\f$ -\infty \f$ for a maximization) without solving the inner Block; so it
 * does if the inner Block is infeasible at \f$ x \f$. In this second case, if
 * the Solver of the inner Block gives a certificate of the infeasibility (an
 * unbounded dual direction), a vertical linearization is read from it as the
 * diagonal ones are. This is only done if the getter of every asset is
 * declared to read one ("AssetFeasibilityCut" in serialize()), which is
 * right for kappa constants, whose certificate is valid away from the
 * current investment when they enter right-hand sides only (intermittent
 * units and lines, and a battery, also with the binary variables of intake
 * and outtake that its kappa multiplies [see
 * BatteryUnitBlock::get_kappa_linearization()]): for a number of copies,
 * which multiplies the columns of a unit, the coefficient is the one that
 * UCBlock::get_replicate_feasibility_cut() says. With the
 * integrality of the active
 * ColVariable relaxed, minimizing \f$ \mathcal{F} \f$ over its domain is
 * therefore a convex nondifferentiable problem, which a Solver for
 * C05Function (e.g., BundleSolver) attached to the InvestmentBlock can solve.
 * Also, one can evaluate the InvestmentFunction at a single investment, or at
 * two of them to compare them, or use it only for its linearization, which
 * gives the sensitivity of the total cost to the capacity of each asset.
 *
 * We do not model some features that a capacity expansion model may have. For
 * instance, one InvestmentFunction has no worst case over a set
 * \f$ \Upsilon \f$ of alternative models of the uncertainty (meta-scenarios),
 * i.e., it does not give
 * \f[
 *   \min_x \; \Bigl\{ \, \sum_{ i = 1 }^m \bigl( c_i ( x_i - \bar x_i )^+ +
 *   d_i ( \bar x_i - x_i )^+ \bigr) + \max_{ \upsilon \in \Upsilon }
 *   Q_\upsilon( x ) \, \Bigr\} \; ,
 * \f]
 * with \f$ Q_\upsilon \f$ the expected operational cost under the model
 * \f$ \upsilon \f$. One can obtain this with one InvestmentFunction
 * \f$ \mathcal{F}_\upsilon \f$ per model, all of them on the same investment,
 * and an outer problem minimizing a variable \f$ v \f$ subject to
 * \f$ v \ge \mathcal{F}_\upsilon( x ) \f$ for all
 * \f$ \upsilon \in \Upsilon \f$. Since the cost of the investment is the same
 * in all of them, \f$ \max_\upsilon \mathcal{F}_\upsilon \f$ is the function
 * above; it is convex if each \f$ \mathcal{F}_\upsilon \f$ is, and any convex
 * combination of the linearizations of the \f$ \mathcal{F}_\upsilon \f$
 * attaining the maximum is a subgradient of it. Also, an investment can only
 * be made in the assets listed above, neither in lines of a network that is
 * not a DCNetworkBlock (e.g., a distribution grid) nor in connections between
 * networks. Finally, the investment is the same for all the stages and all
 * the scenarios, and therefore it cannot depend on the time or on the
 * realization of the uncertainty. */

class InvestmentFunction : public C05Function , public Block {

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*-------------------------------- FRIENDS ---------------------------------*/
/*--------------------------------------------------------------------------*/

 friend class InvestmentFunctionState;

/*--------------------------------------------------------------------------*/
/*---------------------- PUBLIC TYPES OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Public Types
 *  @{ */

 /// public enum representing the types of assets
 /** Public enum representing the types of assets: a UnitBlock, a
  * transmission line, and the second size of a UnitBlock that has two,
  * which goes with an asset of type eUnitBlock on the same unit [see
  * "AssetType" in deserialize()]. */

 enum AssetType { eUnitBlock = 0 , eLine = 1 , eSecondSize = 2 };

 /// public enum representing the sides of the linear constraints
 /** Public enum representing the sides of the linear constraints. */

 enum ConstraintSide { eLHS = 0 , eRHS = 1 };

 /* Since InvestmentFunction is both a ThinVarDepInterface and a Block, it
  * "sees" two definitions of "Index", "Range", and "Subset". These are
  * actually the same, but compilers still don't like it. Disambiguate by
  * declaring we use the ThinVarDepInterface versions (but it could have been
  * the Block versions, as they are the same). */

 using Index    = ThinVarDepInterface::Index;
 using c_Index  = ThinVarDepInterface::c_Index;

 using Range    = ThinVarDepInterface::Range;
 using c_Range  = ThinVarDepInterface::c_Range;

 using Subset   = ThinVarDepInterface::Subset;
 using c_Subset = ThinVarDepInterface::c_Subset;

 using IndexVector = std::vector< Index >;
 using RealVector = std::vector< double >;
 using MultiVector = std::vector< RealVector >;
 using AssetTypeVector = std::vector< AssetType >;

 using VarVector = std::vector< ColVariable * >;
 ///< representing the x variables upon which the function depends

 using ViolatedConstraint = std::pair< Index , ConstraintSide >;

/*--------------------------------------------------------------------------*/
 /// virtualized concrete iterator, templated over const-ness
 /** A single concrete implementation of both ThinVarDepInterface::v_iterator
  * and ThinVarDepInterface::v_const_iterator, parameterized over the abstract
  * base \p Base (the v_iterator / v_const_iterator to derive from) and the
  * underlying \p UnderIt (VarVector::iterator / ::const_iterator). It sifts
  * through the "active" Variable of an InvestmentFunction; the two flavours
  * are the #v_iterator and #v_const_iterator aliases below. */

 template< class Base , class UnderIt >
 class v_iterator_tmpl : public Base
 {
  public:

  using reference = typename Base::reference;
  using pointer   = typename Base::pointer;

  explicit v_iterator_tmpl( UnderIt & itr ) : itr_( itr ) {}
  explicit v_iterator_tmpl( UnderIt && itr ) : itr_( std::move( itr ) ) {}

  Base * clone( void ) override final {
   return( new v_iterator_tmpl( itr_ ) );
   }

  void operator++( void ) override final { ++( itr_ ); }

  reference operator*( void ) const override final { return( *( *itr_ ) ); }
  pointer operator->( void ) const override final { return( *itr_ ); }

  bool operator==( const Base & rhs ) const override final {
   auto tmp = cast( rhs );
   return( tmp ? itr_ == tmp->itr_ : false );
   }
  bool operator!=( const Base & rhs ) const override final {
   auto tmp = cast( rhs );
   return( tmp ? itr_ != tmp->itr_ : true );
   }

  private:

  // debug builds check the dynamic type; release builds trust the caller
  static const v_iterator_tmpl * cast( const Base & rhs ) {
   #ifdef NDEBUG
    return( static_cast< const v_iterator_tmpl * >( & rhs ) );
   #else
    return( dynamic_cast< const v_iterator_tmpl * >( & rhs ) );
   #endif
   }

  UnderIt itr_;
  };

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// concrete iterator over the "active" Variable (non-const flavour)

 using v_iterator =
  v_iterator_tmpl< ThinVarDepInterface::v_iterator , VarVector::iterator >;

 /// concrete iterator over the "active" Variable (const flavour)

 using v_const_iterator =
  v_iterator_tmpl< ThinVarDepInterface::v_const_iterator ,
                   VarVector::const_iterator >;

/*--------------------------------------------------------------------------*/
 /// public enum for the int algorithmic parameters
 /** Public enum describing the different algorithmic parameters of int type
  * that InvestmentFunction has in addition to those of C05Function. The value
  * intLastParInvestmentF is provided so that the list can be easily further
  * extended by derived classes. */

 enum int_par_type_InvestmentF {

  intComputeLinearization = intLastParC05F ,
  ///< determines whether linearizations must be computed
  /**< If nonzero, compute() also computes a linearization of the function
   * at the current point, made of the derivative of the cost of the
   * investment and of the linearization of the operational cost read off
   * the dual values of the inner Block [see the general notes]; if zero,
   * only the value is computed, and the dual values are not read. The
   * default value is 1. */

  intLastParInvestmentF
  ///< first allowed new int parameter for derived classes
  /**< Convenience value for easily allow derived classes to extend the set of
   * int algorithmic parameters. */

 };  // end( int_par_type_InvestmentF )

/*--------------------------------------------------------------------------*/
 /// public enum for the double algorithmic parameters
 /** InvestmentFunction has no double parameter in addition to those of
  * C05Function: dblLastParInvestmentF is the first index that is a
  * parameter of the Solver of the inner Block [see set_par()], and the
  * first one that derived classes can use. */

 enum dbl_par_type_InvestmentF {

  dblLastParInvestmentF = dblLastParC05F
  ///< first allowed new double parameter for derived classes

 };  // end( dbl_par_type_InvestmentF )

/*--------------------------------------------------------------------------*/
 /// public enum for the possible types of events
 /** This enum defines additional types of events that InvestmentFunction can
  * manage. */

 enum event_type_invest_func {
  eAtTheBeginning = e_last_event_type ,
  ///< event to be called right after compute() begins
  /**< Type of events that will be called right after compute() begins,
   * before the inner Block is solved: e.g., a handler can change the data
   * of the inner Block (a scenario) at every evaluation [see
   * ThinComputeInterface::set_event_handler()]. A handler that returns
   * eStopOK, resp. eStopError, ends compute() with kOK, resp. kError, and
   * nothing is computed. */

  e_last_event_type = eAtTheBeginning + 1
  ///< convenience value to define new events
  /**< convenience value to allow derived classes to "extend"
   * event_type_invest_func and define new class-specific events that their
   * compute() can support. */
 };  // end( event_type_invest_func )

/*--------------------------------------------------------------------------*/
 /// public enum for the string algorithmic parameters
 /** Public enum describing the different algorithmic parameters of "string"
  * type that InvestmentFunction has in addition to those of C05Function. The
  * value strLastInvestmentFPar is provided so that the list can be easily
  * further extended by derived classes. */

 enum str_par_type_InvestmentF {

  strOutputFilename = str_par_type_C05F::strLastParC05F ,
  ///< name of the file into which the variable and function values are output
  /**< This is the name of the file into which the variable and function
   * values are output (appended) every time this InvestmentFunction is
   * compute()-ed. If it is empty, then the variable and function values are
   * not output. The default value for this parameter is the empty string. */

  strLastParInvestmentF
  ///< first allowed new string parameter for derived classes
  /**< Convenience value for easily allow derived classes to extend the set of
   * string algorithmic parameters. */

 };  // end( str_par_type_InvestmentF )

/**@} ----------------------------------------------------------------------*/
/*------------- CONSTRUCTING AND DESTRUCTING InvestmentFunction ------------*/
/*--------------------------------------------------------------------------*/
/** @name Constructing and destructing InvestmentFunction
 *  @{ */

 /// constructor of InvestmentFunction, possibly inputting the data
 /** Constructor of InvestmentFunction, taking possibly all the data
  * characterising the function:
  *
  * @param inner_block the only sub-Block of this InvestmentFunction,
  *        representing the problem (B) as stated in the general notes of this
  *        class.
  *
  * @param x an n-vector of pointers to ColVariable representing the x
  *        variable vector in the definition of the function. Note that the
  *        order of the variables in x is crucial, since
  *
  *            THE ORDER OF THE x VECTOR WILL DICTATE THE ORDER OF THE
  *            "ACTIVE" [Col]Variable OF THE InvestmentFunction
  *
  *        That is, get_active_var( 0 ) == x[ 0 ], get_active_var( 1 ) == x[ 1
  *        ], ...
  *
  * @param asset_indices a vector containing the indices of the assets that
  *        are subject to investment. An asset can be either a UnitBlock or a
  *        transmission line. If it is a UnitBlock, then its index is simply
  *        the index that this UnitBlock has within its UCBlock. If it is a
  *        transmission line, then its index is the index that this
  *        transmission line has within its NetworkBlock, the lines of the
  *        carriers of the UCBlock being numbered one carrier after the
  *        other, those of the carrier 0 first (see
  *        UCBlock::get_network_blocks( Index )). The correspondence
  *        between \p asset_indices and \p x is positional, i.e., if \p
  *        asset_indices is not empty, \p asset_indices[ i ] is the index of
  *        the asset associated with the i-th active variable of this function
  *        (given by get_active_var( i )).
  *
  * @param asset_type a vector containing the type of each asset.
  *
  * @param cost a vector containing the coefficients of the linear term of
  *        this function associated with investments. The correspondence
  *        between \p cost and \p x is positional, i.e., the coefficient of
  *        the i-th active variable of this function (given by get_active_var(
  *        i )) is given by \p cost[ i ].
  *
  * @param disinvestment_cost a vector containing the coefficients of the
  *        linear term of this function associated with disinvestments. The
  *        correspondence between \p disinvestment_cost and \p x is
  *        positional, i.e., the coefficient of the i-th active variable of
  *        this function (given by get_active_var( i )) is given by \p
  *        disinvestment_cost[ i ].
  *
  * @param observer a pointer to the Observer of this InvestmentFunction.
  *
  * As the && implies, \p x, \p asset_indices, \p asset_type, \p cost, and
  * \p disinvestment_cost become property of the InvestmentFunction object.
  *
  * All inputs have a default (nullptr, {}, {}, {}, {}, {}, and nullptr,
  * respectively) so that this can be used as the void constructor. */

 InvestmentFunction( Block * inner_block = nullptr , VarVector && x = {} ,
                     IndexVector && asset_indices = {} ,
                     AssetTypeVector && asset_type = {} ,
                     RealVector && cost = {} ,
                     RealVector && disinvestment_cost = {} ,
                     Observer * const observer = nullptr );

/*--------------------------------------------------------------------------*/
 /// de-serialize an InvestmentFunction out of netCDF::NcGroup
 /** The method takes a netCDF::NcGroup supposedly containing all the
  * *numerical* information required to de-serialize the InvestmentFunction,
  * i.e., the assets to invest (indices of UnitBlocks and transmission lines)
  * and linear coefficients and sets the data of this InvestmentFunction. See
  * the comments to InvestmentFunction::serialize() for the detailed
  * description of the expected format of the netCDF::NcGroup.
  *
  * Note that this method does *not* change the set of active variables, that
  * must be initialized independently either before (like, in the
  * constructor) or after a call to this method (cf. set_variable()).
  *
  * Note, however that there is a significant difference between calling
  * deserialize() before or after set_variables(). More specifically, the
  * difference is between calling the method when the current set of "active"
  * Variable is empty, or not. Indeed, in the former case the number of
  * "active" Variable is dictated by the data found in the netCDF::NcGroup;
  * calling set_variables() afterwards with a vector of different size will
  * fail. Symmetrically, if the set of "active" Variable is not empty when
  * this method is called, finding non-conforming data (number of assets to
  * invest) in the netCDF::NcGroup within this method will cause it to
  * fail. Also, note that in the former case the function is "not completely
  * initialized yet" after deserialize(), and therefore it should not be
  * passed to the Observer quite as yet.
  *
  * Usually [de]serialization is done by Block, but InvestmentFunction is a
  * complex enough object so that having its own ready-made [de]serialization
  * procedure may make sense. Besides, it *is* a Block, and therefore the
  * netCDF::NcGroup will have to contain whatever is managed by the
  * serialize() method of the base Block class in addition to the
  * InvestmentFunction-specific data. However, because this method can then
  * conceivably be called when the InvestmentFunction is attached to an
  * Observer (although it is expected to be used before that), it is also
  * necessary to specify if and how a Modification is issued.
  *
  * @param group a netCDF::NcGroup holding the data in the format described
  *        in the comments to serialize();
  *
  * @param issueMod which decides if and how the FunctionMod (with shift()
  *        == FunctionMod::NaNshift, i.e., "everything changed") is issued,
  *        as described in Observer::make_par(). */

 void deserialize( const netCDF::NcGroup & group , ModParam issueMod );

/*--------------------------------------------------------------------------*/

 /// de-serialize an InvestmentFunction out of netCDF::NcGroup
 /** This method simply calls deserialize( group , eNoMod ). Please refer to
  * the comments to that method for details. The value eNoMod is passed as
  * argument, since this method is mostly thought to be used during
  * initialization when "no one is listening". */

 void deserialize( const netCDF::NcGroup & group ) override {
  deserialize( group , eNoMod );
  }

/*--------------------------------------------------------------------------*/
 /// de-serialize taking the inner Block from outside
 /** As deserialize( group , issueMod ), except that the inner Block is NOT
  * created out of the "InnerBlock" sub-group: the given \p inner is used
  * instead. Ownership of \p inner is taken, exactly as for an inner Block
  * read from the file, unless this throws: \p inner is then handed back,
  * still owned by the caller.
  *
  * This is what InvestmentBlock uses when it splits an inner Block [see
  * InvestmentBlock::split_inner()]: each piece is handed to the component
  * built out of the group of the inner Block. */

 void deserialize( const netCDF::NcGroup & group , Block * inner ,
                   ModParam issueMod = eNoMod ) {
  f_external_inner_block = inner;
  try {
   deserialize( group , issueMod );
   }
  catch( ... ) {
   f_external_inner_block = nullptr;
   throw;
   }
  f_external_inner_block = nullptr;
  }

/*--------------------------------------------------------------------------*/
 /// reads a netCDF variable with one value for each of n items
 /** Reads into \p data the variable \p name of \p group, which says one
  * value for each of \p n items, the assets or the linear constraints: a
  * scalar, or a variable of size 1, holds for all of them, and a variable of
  * size \p n gives one each. If the variable is not there, or if \p n is 0,
  * \p data is cleared and false is returned. Any other size is refused,
  * naming the variable: ::deserialize() reads as many values as it is asked
  * to, dropping without a word those of a longer variable, and fails on a
  * shorter one without saying which. Used by deserialize(), and by that of
  * InvestmentBlock for its own variables. */

 template< class T >
 static bool deserialize_one_each( const netCDF::NcGroup & group ,
                                   const std::string & name , Index n ,
                                   std::vector< T > & data ) {
  data.clear();
  const auto var = group.getVar( name );
  if( var.isNull() || ( ! n ) )
   return( false );

  const Index size = var.getDimCount() ? var.getDim( 0 ).getSize() : 1;
  if( ( var.getDimCount() > 1 ) || ( ( size != 1 ) && ( size != n ) ) )
   throw( std::logic_error( "deserialize: the '" + name + "' netCDF "
                            "variable of group '" + group.getName() +
                            "' must be a scalar or have size 1 or " +
                            std::to_string( n ) + ", and it has size " +
                            std::to_string( size ) + "." ) );

  SMSpp_di_unipi_it::deserialize( group , name , size , data , true , true );
  data.resize( n , data.front() );
  return( true );
  }

/*--------------------------------------------------------------------------*/
 /// destructor of InvestmentFunction
 /** Destructor of InvestmentFunction. It destroys the inner Block (if any),
  * releasing its memory. If the inner Block should not be destroyed then,
  * before this InvestmentFunction is destroyed, the pointer to the inner
  * Block must be set to \c nullptr. This can be done by invoking
  * set_inner_block(), passing \c nullptr as a pointer to the new inner Block
  * and \c false to the \c destroy_previous_block parameter. */

 virtual ~InvestmentFunction();

/*--------------------------------------------------------------------------*/
 /// clear method: clears the #v_x vector
 /** Method to "clear" the InvestmentFunction: it clear() the vector
  * #v_x. This destroys the list of "active" Variable without unregistering
  * from them. Not that the InvestmentFunction would have to, but an Observer
  * using it to "implement itself" should. By not having any Variable, the
  * Observer can no longer do that. */

 void clear( void ) override { v_x.clear(); }

/**@} ----------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Other initializations
 *  @{ */

 /// set the whole set of parameters of this InvestmentFunction
 /** The extra Configuration of the given ComputeConfig (see
  * ComputeConfig::f_extra_Configuration), if not nullptr, is assumed to be of
  * type SimpleConfiguration< std::map< std::string , Configuration * > >. If
  * it is not of this type, an exception is thrown. The map in that
  * SimpleConfiguration is meant to provide pointers to a number of
  * Configuration, that should be used in different situations. The following
  * keys, and their corresponding Configuration, are considered:
  *
  * - "BlockConfig": a pointer to a BlockConfig to be applied to the inner
  *    Block of this InvestmentFunction.
  *
  * - "BlockSolverConfig": a pointer to a BlockSolverConfig to be applied to
  *    the inner Block of this InvestmentFunction.
  *
  * - "UnitBlockConfig": a pointer to a BlockConfig to be applied, as it
  *    is, to every piece of the inner Block [see find_pieces()], i.e., to
  *    every UCBlock that carries the investment. Its extra Configuration is
  *    the BlockSolverConfig of the copy of a unit with no copies, which the
  *    derivative with respect to the number of copies solves alone [see
  *    UCBlock::get_replicate_linearization()]: the Solver is applied to an
  *    AbstractBlock that holds the copy as its sub-Block, hence it has to
  *    handle a Block with sub-Block (e.g., a :MILPSolver), and it has to
  *    solve the copy as the unit is solved in the inner Block (e.g., its
  *    continuous relaxation, if that is what the inner Block is solved
  *    for). Without it, the derivative with respect to the number of copies
  *    of a unit with no copies throws, and the copies give no feasibility
  *    cut [see UCBlock::get_replicate_feasibility_cut()].
  *
  * If a key that is not any of the above is provided, an exception is
  * thrown. No pointer is kept by the InvestmentFunction, which keeps a clone
  * of what it needs, so the caller can (and is responsible to) delete any
  * pointer provided.
  *
  * The parameters of the InvestmentFunction itself are set last, as in
  * LagBFunction, once the BlockSolverConfig has given the inner Block its
  * Solver: those that belong to the Solver of the inner Block [see
  * set_par()] are kept and given to it by compute(), so that they reach a
  * Solver that comes after them, or that replaces the one they were given
  * with.
  *
  * If the given pointer to the ComputeConfig is nullptr, then the
  * Configuration of the InvestmentFunction is reset to its default. This
  * means that
  *
  *  (1) all parameters of the InvestmentFunction are reset to their default
  *      values, and those it keeps for the Solver of the inner Block are
  *      forgotten, which leaves that Solver with the parameters its
  *      BlockSolverConfig gives it;
  *
  *  (2) the inner Block (if any) is configured to its default configuration,
  *      its pieces included;
  *
  *  (3) the Solver that this InvestmentFunction has registered in the inner
  *      Block (and in its sub-Block) are unregistered and deleted, any other
  *      one is left alone [see unconfigure_inner_Block_Solver()].
  *
  * If the given pointer to the ComputeConfig is not nullptr but its extra
  * Configuration is nullptr, then (2) and (3) above are performed, unless
  * the ComputeConfig is a differential one. If the pointer to the
  * BlockConfig (if provided) in the extra Configuration is nullptr, then (2)
  * above is performed. If the pointer to the BlockSolverConfig (if
  * provided) in the extra Configuration is nullptr, then (3) above is
  * performed. If the pointer to the "UnitBlockConfig" (if provided) is
  * nullptr, every piece of the inner Block is configured to its default
  * configuration. In a differential ComputeConfig a nullptr changes
  * nothing.
  *
  * @param scfg a pointer to a ComputeConfig. */

 void set_ComputeConfig( const ComputeConfig *scfg = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// sets the set of active Variable of the InvestmentFunction
 /** Sets the set of active Variable of the InvestmentFunction. This method is
  * basically provided to work in tandem with the methods which only load the
  * "numerical data" of the InvestmentFunction, for instance,
  * deserialize(). These (if the variables have not been defined prior to
  * calling them, see below) leave the InvestmentFunction in a somewhat
  * inconsistent state whereby one knows the data but not the input Variable,
  * cue this method.
  *
  * Note that there are two distinct patterns of usage:
  *
  * - set_variables() is called *before* deserialize();
  *
  * - set_variables() is called *after* deserialize().
  *
  * In the former case, after the call to set_variables(), the
  * InvestmentFunction has active variables, but data necessary for its
  * computation is not present. In the latter case, the data is there, except
  * that the InvestmentFunction has no input Variable; the object is in a
  * not-fully-consistent defined state. Having an Observer (then, Solver)
  * dealing with a call to set_variables() would be possible by issuing a
  * FunctionModVars( ... , AddVar ), but this is avoided because this method
  * is only thought to be called during initialization where the Observer is
  * not there already, whence no "issueMod" parameter.
  *
  * @param x a n-vector of pointers to ColVariable representing the x variable
  *        vector in the definition of the function. Note that the order of
  *        the variables in x is crucial, since the i-th asset (whether
  *        already provided, or to be provided later, cf. discussion above)
  *        invests in the i-th active Variable, unless a mapping says
  *        otherwise [see set_asset_variable_indices()], and its linear
  *        coefficients are those of that Variable in the linear term of this
  *        function.
  *
  *        After the call to this method, <tt>x[ 0 ] == get_active_var( 0 ),
  *        x[ 1 ] = get_active_var( 1 )</tt>, ...
  *
  * As the && implies, x become property of the InvestmentFunction object. */

 void set_variables( VarVector && x );

/*--------------------------------------------------------------------------*/
 /// set the (only) sub-Block of the InvestmentFunction
 /** This method sets the only sub-Block of the InvestmentFunction
  * (a.k.a. Block B representing problem (B) in the definition of this
  * InvestmentFunction).
  *
  * @param block the pointer to a Block satisfying the conditions stated in
  *        the definition of this InvestmentFunction.
  *
  * @param destroy_previous_block indicates whether the previous inner Block
  *        must be destroyed. The default value of this parameter is \c true,
  *        which means that the previous inner Block (if any) is destroyed and
  *        its allocated memory is released; otherwise, it is given back
  *        with nullptr as its father. The inner Block given again is
  *        never destroyed: the method then does nothing.
  *
  * If \p block == nullptr, the previous inner Block (if any) is detached and
  * the InvestmentFunction is left with no inner Block, i.e., with no
  * sub-Block at all. */

 void set_inner_block( Block * block , bool destroy_previous_block = true )
 {
  if( ( v_Block.size() == 1 ) && ( block == v_Block.front() ) )
   return;  // the given Block is already here, and it is not deleted

  // un-do the BlockSolverConfig-uration of the outgoing inner Blocks, i.e.,
  // remove the Solver that this InvestmentFunction has registered there
  unconfigure_inner_Block_Solver();

  // the outgoing inner Blocks are deleted, or else given back with no
  // father
  for( auto old : v_Block )
   if( destroy_previous_block )
    delete old;
   else if( old && ( old->get_f_Block() == this ) )
    old->set_f_Block( nullptr );

  v_Block.clear();

  // detaching the inner Block, which is what a nullptr means here, leaves
  // the sub-Block vector empty, as in BendersBFunction
  if( block ) {
   v_Block.push_back( block );
   block->set_f_Block( this );
   }

  send_nuclear_modification();
  set_pieces();
  }

/*--------------------------------------------------------------------------*/
 using C05Function::set_par;  // restore the hidden overloaded methods
 using C05Function::get_int_par;
 using C05Function::get_dbl_par;
 using C05Function::get_str_par;
 using C05Function::get_vint_par;
 using C05Function::get_vdbl_par;
 using C05Function::get_vstr_par;

 /// set a given integer (int) numerical parameter
 /** Set a given integer (int) numerical parameter. InvestmentFunction takes
  * care of the following parameters:
  *
  * - #intGPMaxSz: This parameter specifies the maximum number of
  *                linearizations that can be stored in the global pool. The
  *                default value for this parameter is defined by the
  *                C05Function.
  *
  * - #intComputeLinearization: This parameter indicates whether
  *                             linearizations must be computed. The default
  *                             value is 1, which means that linearizations
  *                             are computed.
  *
  * The others are parameters of the Solver of the inner Block, as in
  * LagBFunction: those of ThinComputeInterface (#intMaxIter, #intMaxThread,
  * #intEverykIt) under their own name, #intLPMaxSz as the
  * CDASolver::intMaxDSol of the Solver, as in BendersBFunction, and each
  * index >= #intLastParInvestmentF as the parameter of the Solver with
  * index Solver::intLastAlgPar plus the difference, i.e., those that the
  * :Solver adds to the ones of Solver [see int_par_str2idx()]. They are
  * kept in a ComputeConfig that compute() gives to the Solver before
  * solving the inner Block, the whole of it when the Solver is a new one
  * (hence a parameter given before the Solver is there, or before it is
  * replaced by another BlockSolverConfig, is not lost), and only when
  * something has changed otherwise [see set_ComputeConfig()]. A parameter
  * of the :Solver itself can only be given once the Solver is there, as
  * its index says nothing without it.
  *
  * @param par The parameter to be set.
  *
  * @param value The value of the parameter. */

 void set_par( idx_type par , int value ) override;

/*--------------------------------------------------------------------------*/
 /// set a given float (double) numerical parameter
 /** Set a given float (double) numerical parameter. InvestmentFunction takes
  * care of the following parameters:
  *
  * - #dblAAccMlt
  *
  * - #dblAbsAcc, #dblUpCutOff and #dblLwCutOff, in the units of the value
  *   w ( v + l ): each compute() gives the Solver a cutoff c as c / w - l and
  *   the accuracy a as a / w, as LagBFunction does, none of them if w <= 0.
  *   A cutoff set to NaN is no cutoff, i.e., + INF for #dblUpCutOff and
  *   - INF for #dblLwCutOff, which the Solver is given as such.
  *
  * The others are parameters of the Solver of the inner Block, given to it
  * as those of set_par( idx_type , int ) are: those of ThinComputeInterface
  * (#dblMaxTime, #dblEveryTTm) under their own name, #dblRelAcc as the
  * Solver::dblRelAcc of the Solver and #dblRAccLin and #dblAAccLin as its
  * CDASolver::dblRAccDSol and CDASolver::dblAAccDSol, as in
  * BendersBFunction, since the linearization comes from the dual solution,
  * and each index >= #dblLastParInvestmentF as the parameter of the Solver
  * with index Solver::dblLastAlgPar plus the difference.
  *
  * @param par The parameter to be set.
  *
  * @param value The value of the parameter. */

 void set_par( idx_type par , double value ) override;

/*--------------------------------------------------------------------------*/
 /// gives the estimate [ lo , up ] of the value to the inner Solver
 /** Gives the estimate [ \p lo , \p up ] of the value of the
  * InvestmentFunction at the current point [see
  * ThinComputeInterface::set_value_estimate()] at once to the Solver of
  * the inner Block, in its units as #dblUpCutOff and #dblLwCutOff:
  * [ lo / w - l , up / w - l ], with l the linear term at the current
  * point. The InvestmentFunction keeps nothing: the estimate is dropped if
  * w <= 0 or if the inner Block has no Solver yet. A compute() that does
  * not reach the one of the Solver (say, because the linear constraints are
  * violated, or nothing has changed since the last one) takes the estimate
  * back from it, so that it serves that compute() only. */

 void set_value_estimate( double lo = - Inf< double >() ,
			  double up = Inf< double >() ) override;

/*--------------------------------------------------------------------------*/
 /// set a given string parameter
 /** Set a given string parameter. InvestmentFunction takes care of
  * #strOutputFilename; each index >= #strLastParInvestmentF is a parameter
  * of the Solver of the inner Block, as in set_par( idx_type , int ), and
  * any other parameter is handled by the C05Function.
  *
  * @param par The parameter to be set.
  *
  * @param value The value of the parameter. */

 void set_par( idx_type par , std::string && value ) override;

/*--------------------------------------------------------------------------*/
 /// set a given vector-of-int parameter
 /** InvestmentFunction has no vector-of-int parameter, and nor has
  * C05Function: each index >= C05Function::vintLastParC05F is a parameter
  * of the Solver of the inner Block, as in set_par( idx_type , int ). */

 void set_par( idx_type par , std::vector< int > && value ) override;

/*--------------------------------------------------------------------------*/
 /// set a given vector-of-double parameter
 /** As set_par( idx_type , std::vector< int > && ), for vectors of double.
  */

 void set_par( idx_type par , std::vector< double > && value ) override;

/*--------------------------------------------------------------------------*/
 /// set a given vector-of-string parameter
 /** As set_par( idx_type , std::vector< int > && ), for vectors of string.
  */

 void set_par( idx_type par , std::vector< std::string > && value )
  override;

/** @} ---------------------------------------------------------------------*/
/*------------------- METHODS FOR HANDLING THE PARAMETERS ------------------*/
/*--------------------------------------------------------------------------*/
/** @name Handling the parameters of the InvestmentFunction
 *
 * The parameters of the Solver of the inner Block are read and written as
 * if they were those of the InvestmentFunction [see set_par()]: by name,
 * those of the :Solver that the Solver class does not have, and that are
 * not those of C05Function, are found among those of the Solver, and their
 * indices are translated as set_par() says; by index, a parameter given to
 * the InvestmentFunction is the value it was given, and one that has not
 * been given is that of the Solver, or the default without a Solver.
 *  @{ */

 [[nodiscard]] idx_type get_num_int_par( void ) const override;

 [[nodiscard]] idx_type get_num_dbl_par( void ) const override;

 [[nodiscard]] idx_type get_num_str_par( void ) const override;

 [[nodiscard]] idx_type get_num_vint_par( void ) const override;

 [[nodiscard]] idx_type get_num_vdbl_par( void ) const override;

 [[nodiscard]] idx_type get_num_vstr_par( void ) const override;

/*--------------------------------------------------------------------------*/

 [[nodiscard]] int get_int_par( idx_type par ) const override;

 [[nodiscard]] double get_dbl_par( idx_type par ) const override;

 [[nodiscard]] const std::string & get_str_par( idx_type par )
  const override;

 [[nodiscard]] const std::vector< int > & get_vint_par( idx_type par )
  const override;

 [[nodiscard]] const std::vector< double > & get_vdbl_par( idx_type par )
  const override;

 [[nodiscard]] const std::vector< std::string > & get_vstr_par(
                                            idx_type par ) const override;

/*--------------------------------------------------------------------------*/

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override;

 [[nodiscard]] double get_dflt_dbl_par( idx_type par ) const override;

 [[nodiscard]] const std::string & get_dflt_str_par( idx_type par )
  const override;

 [[nodiscard]] const std::vector< int > & get_dflt_vint_par( idx_type par )
  const override;

 [[nodiscard]] const std::vector< double > & get_dflt_vdbl_par(
                                            idx_type par ) const override;

 [[nodiscard]] const std::vector< std::string > & get_dflt_vstr_par(
                                            idx_type par ) const override;

/*--------------------------------------------------------------------------*/

 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] idx_type dbl_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] idx_type str_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] idx_type vint_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] idx_type vdbl_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] idx_type vstr_par_str2idx( const std::string & name )
  const override;

/*--------------------------------------------------------------------------*/

 [[nodiscard]] const std::string & int_par_idx2str( idx_type idx )
  const override;

 [[nodiscard]] const std::string & dbl_par_idx2str( idx_type idx )
  const override;

 [[nodiscard]] const std::string & str_par_idx2str( idx_type idx )
  const override;

 [[nodiscard]] const std::string & vint_par_idx2str( idx_type idx )
  const override;

 [[nodiscard]] const std::string & vdbl_par_idx2str( idx_type idx )
  const override;

 [[nodiscard]] const std::string & vstr_par_idx2str( idx_type idx )
  const override;

/** @} ---------------------------------------------------------------------*/
/*-------- METHODS FOR HANDLING THE State OF THE InvestmentFunction --------*/
/*--------------------------------------------------------------------------*/
/** @name Handling the State of the InvestmentFunction
 */

 State * get_State( void ) const override;

/*--------------------------------------------------------------------------*/

 void put_State( const State & state ) override;

/*--------------------------------------------------------------------------*/

 void put_State( State && state ) override;

/*--------------------------------------------------------------------------*/

 void serialize_State( netCDF::NcGroup & group ,
		       const std::string & sub_group_name = "" )
  const override;

/*--------------------------------------------------------------------------*/
/*----------------- METHODS FOR MANAGING THE "IDENTITY" --------------------*/
/*--------------------------------------------------------------------------*/
/** @name Managing the "identity" of the InvestmentFunction
 *
 * Actually implement the methods of ThinComputeInterface relative to
 * temporarily changing the "identity" of the InvestmentFunction.
 *
 *  @{ */

 /// set the "identity" of the InvestmentFunction
 /** Actually implement the ThinComputeInterface::set_id() by setting the f_id
  * member of the InvestmentFunction class, which is initialized with "this"
  * in the constructor. InvestmentFunction always uses f_id to try to "lock
  * and own" the Block. This method allows to change f_id ("lend another
  * identity"); when called with nullptr argument, the id() is reset to the
  * default "this". Also, if the inner Block is set and has registered Solver,
  * their identity is also set (or reset) in anticipation that they also may
  * have to lock() the inner Block during their line of work. */

 void set_id( void * id = nullptr ) override
 {
  if( f_id == id )  // nothing to do
   return;          // silently (and cowardly) return

  f_id = id ? id : this;

  // propagate downwards the id change
  for( auto block : v_Block )
   for( auto s : block->get_registered_solvers() )
    s->set_id( id );
  }

/**@} ----------------------------------------------------------------------*/
/*---------------------- METHODS FOR EVENTS HANDLING -----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Set event handlers
 *
 *  InvestmentFunction manages the following events:
 *
 * - eAtTheBeginning, called just after compute() begins;
 *
 * - eBeforeTermination, called just before compute() terminates;
 *
 * As the rule of ThinComputeInterface on the events wants [see the comments
 * to set_event_handler() there], the information on the solution is that of
 * the current compute(): in eAtTheBeginning there is none yet, hence
 * get_value(), get_lower_estimate() and get_upper_estimate() give what they
 * give with no value and has_linearization() is false, while in
 * eBeforeTermination they give what the compute() has found.
 *
 * Events have to be set with set_event_handler() for them to be called.
 * @{ */

 /// register a new event handler, returning its id
 /** The new event handler is added at the back of v_events[ type ]. As the &&
  * tells, the event handler becomes property of the InvestmentFunction, which
  * is completely OK if, as one expects, it is defined via a lambda
  * function. The method returns a unique id for the handler, which can (and
  * must) be later used to remove the handler before it becomes invalid. Note
  * that the handler is type-specific, i.e., two event handlers of different
  * types can have the same id; in other words, the "real" id is the pair (
  * type , id ). An exception is thrown if the InvestmentFunction is not
  * capable of handling this type or event for whatever reason, among which
  * that it has exhausted the available maximum number of event handlers slots
  * for the given type. */

 EventID set_event_handler( int type , EventHandler && event ) override
 {
  if( ( type != eBeforeTermination ) && ( type != eAtTheBeginning ) )
   throw( std::invalid_argument( "InvestmentFunction: unsupported event "
                                 "type " + std::to_string( type ) ) );

  if( v_events[ type ].size() > std::numeric_limits< EventID >::max() )
   throw( std::invalid_argument( "InvestmentFunction: too many event handlers"
				 " for type" + std::to_string( type ) ) );

  EventID id = v_events[ type ].size();
  v_events[ type ].push_back( std::move( event ) );

  return( id );
  }

/*--------------------------------------------------------------------------*/
 /// unregister an existing event handler
 /** Removes the event handler with the given id from the list of those
  * registered for the given type. If there is no event handler with the given
  * id for the given type, exception will be thrown. */

 void reset_event_handler( int type , EventID id ) override;

/*--------------------------------------------------------------------------*/
 /// returns the maximum number of event types of the InvestmentFunction

 [[nodiscard]] virtual EventID max_event_number() const {
  return( e_last_event_type );
  }

/**@} ----------------------------------------------------------------------*/
/*---- METHODS FOR HANDLING "ACTIVE" Variable IN THE InvestmentFunction ----*/
/*--------------------------------------------------------------------------*/
/** @name Methods for handling the set of "active" Variable in the
 * InvestmentFunction; this is the actual concrete implementation exploiting
 * the vector v_x of pointers.
 * @{ */

 Index get_num_active_var() const override final {
  return( v_x.size() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 Index is_active( const Variable * const var ) const override final
 {
  auto idx = std::find( v_x.begin() , v_x.end() , var );
  if( idx == v_x.end() )
   return( Inf< Index >() );
  else
   return( std::distance( v_x.begin() , idx ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 Variable * get_active_var( Index i ) const override final {
  return( v_x[ i ] );
  }

/*--------------------------------------------------------------------------*/

 v_iterator * v_begin( void ) override final {
  return( new InvestmentFunction::v_iterator( v_x.begin() ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 v_const_iterator * v_begin( void ) const override final {
  return( new InvestmentFunction::v_const_iterator( v_x.begin() ) );
  }

/*--------------------------------------------------------------------------*/

 v_iterator * v_end( void ) override final {
  return( new InvestmentFunction::v_iterator( v_x.end() ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 v_const_iterator * v_end( void ) const override final {
  return( new InvestmentFunction::v_const_iterator( v_x.end() ) );
  }

/**@} ----------------------------------------------------------------------*/
/*------------- METHODS FOR MODIFYING THE InvestmentFunction ---------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for modifying the InvestmentFunction
 *  @{ */

/*--------------------------------------------------------------------------*/
 /// remove the i-th active Variable
 /** This method removes the active Variable whose index is \p i.
  *
  * @param i the index of the Variable to be removed. It must be an integer
  *        between 0 and get_num_active_var() - 1.
  *
  * @param issueMod decides if and how the C05FunctionModVarsRngd is
  *        issued, as described in Observer::make_par(); its shift() is the
  *        one remove_actives() gives. */

 void remove_variable( Index i , ModParam issueMod = eModBlck )
  override final;

/*--------------------------------------------------------------------------*/
 /// remove a range of active Variable
 /** This method removes a range of "active" Variable.
  *
  * @param range contains the indices of the Variable to be deleted
  *        (hence, range.second <= get_num_active_var());
  *
  * @param issueMod decides if and how the C05FunctionModVarsRngd is
  *        issued, as described in Observer::make_par(); its shift() is the
  *        one remove_actives() gives. */

 void remove_variables( Range range , ModParam issueMod = eModBlck )
  override final;

/*--------------------------------------------------------------------------*/
 /// remove a subset of Variable
 /** This method removes all the Variable in the given set of indices. If \p
  * indices is empty, all Variable are removed.
  *
  * @param indices a Subset & containing the indices of the Variable to be
  *        removed, i.e., integers between 0 and get_num_active_var() - 1. If
  *        \p indices is empty, all Variable are removed.
  *
  * @param ordered a bool indicating if \p indices is already ordered in
  *        increasing sense (otherwise this is done inside the method, which
  *        is why \p indices is not const).
  *
  * @param issueMod decides if and how the C05FunctionModVars is issued, as
  *        described in Observer::make_par(); its shift() is the one
  *        remove_actives() gives. */

 void remove_variables( Subset && indices , bool ordered = false ,
                        ModParam issueMod = eModBlck ) override final;

/*--------------------------------------------------------------------------*/
 /// sets the mapping from assets to active variables
 /** Sets which active variable each asset invests in: \p avi has one entry per
  * asset, and avi[ i ] is the index of asset i's variable among the active
  * ones.
  *
  * This is needed when several InvestmentFunction share the same active
  * variables (as the components of an InvestmentBlock may do) but each
  * invests only in some of them, so there are more variables than assets and
  * the position alone does not say which variable an asset uses.
  *
  * If \p avi is empty (the default) the mapping is the identity: asset i uses
  * the i-th active variable.
  *
  * The function changes with the mapping: the FunctionMod with shift()
  * == NaN is issued [see send_nuclear_modification()], the global pool is
  * emptied and the next compute() solves the inner Block again.
  *
  * @param avi one entry per asset, each the index of its variable among the
  *        active ones. */

 void set_asset_variable_indices( std::vector< Index > avi ) {
  if( ! avi.empty() ) {
   if( avi.size() != v_asset_indices.size() )
    throw( std::logic_error( "InvestmentFunction::set_asset_variable_indices: "
                             "the mapping has " +
                             std::to_string( avi.size() ) +
                             " entries, but there are " +
                             std::to_string( v_asset_indices.size() ) +
                             " assets" ) );
   check_indices( avi , v_x.size() , "InvestmentFunction::"
                  "set_asset_variable_indices: variable index" );
   }
  v_asset_var_index = std::move( avi );

  // the function is another one [see send_nuclear_modification()]
  send_nuclear_modification();
  }

/*--------------------------------------------------------------------------*/
 /// sets the per-asset variable baseline (multi-period transition cost)
 /** Sets, for each asset, which active variable provides its *baseline*, i.e.,
  * "the amount there was before": the (dis)investment cost of asset i is then
  * computed on  d = x - baseline  as  max( c+ d , -c- d )  -- a function of
  * BOTH variables, so the subgradient gets a mirrored entry on the baseline
  * variable. This realizes the multi-period transition cost: the component of
  * period t declares the design variable of period t-1 as its baseline.
  *
  * If \p bvi is empty (the default) the baseline of each asset is the
  * InstalledQuantity datum, as in the single-period case.
  *
  * A variable baseline cannot be combined with the InstalledQuantity datum in
  * the same InvestmentFunction (ambiguous: which "before"?): it throws.
  *
  * As for set_asset_variable_indices(), the FunctionMod with shift() ==
  * NaN is issued.
  *
  * @param bvi one entry per asset, each the index of its baseline variable
  *        among the active ones. */

 void set_asset_baseline_variable_indices( std::vector< Index > bvi ) {
  if( ! bvi.empty() ) {
   if( bvi.size() != v_asset_indices.size() )
    throw( std::logic_error(
     "InvestmentFunction::set_asset_baseline_variable_indices: the baseline "
     "mapping has " + std::to_string( bvi.size() ) + " entries, but there are "
     + std::to_string( v_asset_indices.size() ) + " assets" ) );
   check_indices( bvi , v_x.size() , "InvestmentFunction::"
                  "set_asset_baseline_variable_indices: variable index" );
   if( ! v_installed_quantity.empty() )
    throw( std::logic_error(
     "InvestmentFunction::set_asset_baseline_variable_indices: a variable "
     "baseline cannot be combined with InstalledQuantity" ) );
   }
  v_asset_baseline_var_index = std::move( bvi );

  // the function is another one [see send_nuclear_modification()]
  send_nuclear_modification();
  }

/*--------------------------------------------------------------------------*/
 /// returns the per-asset variable-baseline mapping (empty: InstalledQuantity)

 const std::vector< Index > & get_asset_baseline_variable_indices() const {
  return( v_asset_baseline_var_index );
  }

/*--------------------------------------------------------------------------*/
 /// returns the asset -> variable mapping (empty => identity)

 const std::vector< Index > & get_asset_variable_indices() const {
  return( v_asset_var_index );
  }

/*--------------------------------------------------------------------------*/
 /// returns the most the i-th asset may grow over its baseline

 double get_max_investment( Index i ) const
 {
  if( i < v_max_investment.size() )
   return( v_max_investment[ i ] );

  return( Inf< double >() );
  }

/*--------------------------------------------------------------------------*/
 /// returns the most the i-th asset may shrink below its baseline

 double get_max_disinvestment( Index i ) const
 {
  if( i < v_max_disinvestment.size() )
   return( v_max_disinvestment[ i ] );

  return( Inf< double >() );
  }

/*--------------------------------------------------------------------------*/
 /// sets the implicit linear constraints on the assets
 /** Sets the linear constraints  lb <= A x <= ub  enforced by the
  * InvestmentFunction via its vertical linearizations (for instance caps or
  * budgets over the assets under investment).
  *
  * It is the programmatic counterpart of reading the Constraints_A,
  * Constraints_LowerBound and Constraints_UpperBound netCDF fields: use it
  * when the function is built in memory rather than read from a file.
  *
  * PER-ASSET semantics, as the netCDF format declares
  * (NumConstraints x NumAssets): each row of \p A has one coefficient per
  * ASSET, and column j multiplies the variable of asset j (asset_var( j )),
  * wherever the mapping puts it. \p lb and \p ub have one entry per
  * constraint (per row of \p A).
  *
  * The domain changes with them: the FunctionMod with shift() == NaN is
  * issued, and the global pool, with its vertical linearizations, emptied.
  *
  * @param A coefficient matrix: one row per constraint, one column per asset.
  * @param lb lower bounds, one per constraint.
  * @param ub upper bounds, one per constraint. */

 void set_implicit_constraints( MultiVector A , RealVector lb , RealVector ub )
 {
  if( ( lb.size() != A.size() ) || ( ub.size() != A.size() ) )
   throw( std::logic_error( "InvestmentFunction::set_implicit_constraints: "
                            "A, lb and ub need one entry per constraint" ) );
  for( Index i = 0 ; i < A.size() ; ++i ) {
   if( A[ i ].size() != v_asset_indices.size() )
    throw( std::logic_error( "InvestmentFunction::set_implicit_constraints: "
                             "each row of A needs one coefficient per "
                             "asset" ) );
   if( lb[ i ] > ub[ i ] )
    throw( std::logic_error( "InvestmentFunction::set_implicit_constraints: "
                             "lb[ i ] > ub[ i ]" ) );
   }
  v_A = std::move( A );
  v_constraints_lower_bound = std::move( lb );
  v_constraints_upper_bound = std::move( ub );

  // the domain is another one, and so are its vertical linearizations
  send_nuclear_modification();
  }

/*--------------------------------------------------------------------------*/
 /// sets the limits on the change of each asset over its baseline
 /** Sets, for each asset, the most it may grow over its baseline \f$ \bar
  * x_i \f$ and the most it may shrink below it, i.e., \f$ - \p max_dis[ i ]
  * \le x_i - \bar x_i \le \p max_inv[ i ] \f$, the baseline being the one of
  * the costs [see set_asset_baseline_variable_indices()]. This
  * InvestmentFunction does not impose them: the InvestmentBlock holding it
  * makes them rows of its own [see
  * InvestmentBlock::generate_abstract_constraints()].
  *
  * It is the programmatic counterpart of reading the MaxInvestment and
  * MaxDisinvestment netCDF fields. Each vector is either empty, meaning +
  * INF for every asset, or has one entry per asset, each >= 0. Since the
  * function does not change, no Modification is issued; the rows of the
  * InvestmentBlock are not changed either, hence this is meant to be
  * called before they are generated.
  *
  * @param max_inv the most each asset may grow over its baseline.
  * @param max_dis the most each asset may shrink below its baseline. */

 void set_variation_limits( RealVector max_inv , RealVector max_dis ) {
  for( const auto * v : { & max_inv , & max_dis } ) {
   if( ( ! v->empty() ) && ( v->size() != v_asset_indices.size() ) )
    throw( std::logic_error( "InvestmentFunction::set_variation_limits: one "
                             "limit per asset is needed" ) );
   for( auto l : *v )
    if( ! ( l >= 0 ) )
     throw( std::invalid_argument( "InvestmentFunction::set_variation_limits:"
                                   " a limit must be >= 0" ) );
   }
  v_max_investment = std::move( max_inv );
  v_max_disinvestment = std::move( max_dis );
  }

/** @} ---------------------------------------------------------------------*/
/*----------- METHODS FOR Saving THE DATA OF THE InvestmentFunction --------*/
/*--------------------------------------------------------------------------*/
/** @name Saving the data of the InvestmentFunction
 *  @{ */

 using Block::serialize;  // restore the hidden overloaded methods
 using Block::print;

 /// serialize an InvestmentFunction into a netCDF::NcGroup
 /** Serialize an InvestmentFunction into a netCDF::NcGroup. Note that,
  * InvestmentFunction being both a Function and a Block, the netCDF::NcGroup
  * will have to have the "standard format of a :Block", meaning whatever is
  * managed by the serialize() method of the base Block class, plus the
  * InvestmentFunction-specific data with the following format. A variable
  * that is said below to be either a scalar or indexed over "NumAssets" (or
  * "NumConstraints") can also have size 1: as a scalar, it then holds for
  * all the assets (or constraints). Any other size is refused.
  *
  * - The attributes "ReplicateBatteryUnits" and "ReplicateIntermittentUnits"
  *   and the variable "AssetMethod" are refused: how each asset is sized is
  *   said by "AssetSetter".
  *
  * - The dimension "NumAssets" containing the number of assets that are
  *   subject to investment. This dimension is optional. If it is not
  *   provided, then it is assumed that NumAssets = 0.
  *
  * - The one-dimensional variable "Assets", of type netCDF::Uint() and
  *   indexed over "NumAssets", containing the indices of the assets that are
  *   subject to investment. An asset can be a UnitBlock, the converter of a
  *   BatteryUnitBlock or a transmission line. If it is a UnitBlock or the
  *   converter of a BatteryUnitBlock, then its index is simply the index
  *   that this UnitBlock has within its UCBlock. If it is a transmission
  *   line, then its index is the index that this transmission line has
  *   within its NetworkBlock, the lines of the carriers of the UCBlock being
  *   numbered one carrier after the other, those of the carrier 0 first: the
  *   line l of carrier c has index L_0 + ... + L_{c-1} + l, L_k being the
  *   number of lines of carrier k.
  *
  * - The one-dimensional variable "AssetType", of type netCDF::Uint(), which
  *   is either a scalar or indexed over "NumAssets", indicating the type of
  *   the i-th asset. For a UnitBlock, the type is 0, and for a transmission
  *   line, the type is 1. A UnitBlock with two sizes, as a BatteryUnitBlock
  *   with its storage and its converter, can be two assets: the first size
  *   is the asset of type 0 and the second one an asset of type 2 with the
  *   same index; the two are written together, the unit being handed the
  *   two values, and an asset of type 2 with no asset of type 0 on the same
  *   unit is refused. If it is a scalar, then we assume that AssetType[i]
  *   = AssetType[0] for all i in {0, ..., NumAssets - 1}. This variable is
  *   optional. If it is not provided, then we assume that AssetType[i] = 0
  *   for each i in {0, ..., NumAssets - 1}.
  *
  * - The one-dimensional variables "AssetSetter" and "AssetLinearization",
  *   of type netCDF::NcString and indexed over "NumAssets", containing the
  *   names in the methods factory of the method that writes the investment
  *   in the i-th asset and of the one that reads back the derivative of the
  *   value of the inner Block with respect to it. Both are called on the
  *   UCBlock at the root of the inner Block, or on each of them when there
  *   are several (the pieces of the inner Block [see find_pieces()], the
  *   scenarios or the stages), with the index of the asset in "Assets": for
  *   instance
  *   "UCBlock::resize_unit" and "UCBlock::get_resize_unit_linearization",
  *   "UCBlock::replicate" and "UCBlock::get_replicate_linearization", or
  *   "UCBlock::resize_line" and "UCBlock::get_resize_line_linearization".
  *   These Blocks are reached by the paths set with the inner Block [see
  *   set_pieces()], and a name "<class>::<method>" is called only on a Block
  *   of that class. This InvestmentFunction does not know what they do. The
  *   assets with the same setter are written with one call, and read back
  *   with one call. The two variables are optional, and go together: if they
  *   are not provided, the names are worked out when the inner Block is set,
  *   from "AssetType": a line is "UCBlock::resize_line", and a unit
  *   is "UCBlock::resize_unit" if its class registers "<classname>::resize",
  *   and "UCBlock::replicate" otherwise; the second size of a unit takes the
  *   names of its first. The setter of an asset takes ( MF_dbl_sp ,
  *   Subset && , bool ) and the getter ( MF_dbl_msp , c_Subset & , bool ),
  *   save for the two assets of a pair (types 0 and 2 on the same unit), for
  *   which the setter takes ( MF_dbl_sp , MF_dbl_sp , Subset && , bool ) and
  *   the getter ( MF_dbl_msp , MF_dbl_msp , c_Subset & , bool ), the first
  *   value of each pair for the asset of type 0 and the second for that of
  *   type 2. The two assets of a pair have the same setter, getter and
  *   AssetFeasibilityCut.
  *
  * - The variable "AssetFeasibilityCut", of type netCDF::NcUint, which is
  *   either a scalar or indexed over "NumAssets": 1 if the getter of the
  *   i-th asset also gives the coefficient of a feasibility cut when the
  *   inner Block is proved infeasible, reading an unbounded dual direction in
  *   place of the duals; 0 if it does not, and then a point at which the
  *   inner Block is infeasible is reported with no cut. This variable is
  *   optional. If it is not provided, then it is 1 everywhere. The copies
  *   of a unit, read by "UCBlock::get_replicate_linearization", multiply
  *   its columns: their coefficient is read by
  *   "UCBlock::get_replicate_feasibility_cut" instead, which solves a copy
  *   of the unit [see "UnitBlockConfig" in set_ComputeConfig()].
  *
  * - The variable "InstalledQuantity", of type netCDF::NcDouble(), which is
  *   either a scalar or indexed over "NumAssets". If it is a scalar, then we
  *   assume that InstalledQuantity[i] = InstalledQuantity[0] for all i in {0,
  *   ..., NumAssets - 1}. The i-th element of this vector provides the amount
  *   of the i-th asset that is currently installed in the system and,
  *   therefore, that is not subject to investment costs. This variable is
  *   optional. If it is not provided, then InstalledQuantity[i] = 0 for all
  *   i in {0, ..., NumAssets - 1}.
  *
  * Let \f$ x_i \f$ be the value of the i-th active Variable of this
  * InvestmentFunction and \f$ \bar x_i \f$ =
  * InstalledQuantity[i]. If \f$ x_i > \bar x_i \f$, then the i-th asset is
  * subject to investment, and if \f$ x_i < \bar x_i \f$, to disinvestment.
  * Because the cost of investment is typically different from the cost of
  * disinvestment, the fixed (dis)investment cost of the i-th asset is
  * \f[
  *   \begin{cases}
  *     c_i \, ( x_i - \bar x_i ) & \text{if } x_i > \bar x_i \; , \\
  *     d_i \, ( \bar x_i - x_i ) & \text{if } x_i \le \bar x_i \; ,
  *   \end{cases}
  * \f]
  * with \f$ c_i \f$ = Cost[i] and \f$ d_i \f$ = DisinvestmentCost[i] [see
  * (1) in the class comments].
  *
  * - The one-dimensional variable "Cost", of type netCDF::NcDouble(), which
  *   is either a scalar or indexed over "NumAssets", containing the fixed
  *   (linear) cost of investing in one unit of each asset. This variable thus
  *   defines the coefficients "c" (see above) of the linear term of the
  *   function represented by this InvestmentFunction. If it is a scalar, then
  *   we assume that Cost[i] = Cost[0] for all i in {0, ..., NumAssets -
  *   1}. The i-th element of this vector is associated with the i-th asset
  *   and, therefore, with the i-th active ColVariable of this
  *   InvestmentFunction. This variable is optional. If it is not provided
  *   then all investment costs are considered to be zero.
  *
  * - The one-dimensional variable "DisinvestmentCost", of type
  *   netCDF::NcDouble(), which is either a scalar or indexed over
  *   "NumAssets", containing the fixed (linear) cost of disinvesting in one
  *   unit of each asset. This variable thus defines the coefficients "d" (see
  *   above) of the linear term of the function represented by this
  *   InvestmentFunction. If it is a scalar, then we assume that
  *   DisinvestmentCost[i] = DisinvestmentCost[0] for all i in {0, ...,
  *   NumAssets - 1}. The i-th element of this vector is associated with the
  *   i-th asset and, therefore, with the i-th active ColVariable of this
  *   InvestmentFunction. This variable is optional. If it is not provided
  *   then all disinvestment costs are considered to be zero.
  *
  * - The one-dimensional variables "MaxInvestment" and "MaxDisinvestment",
  *   of type netCDF::NcDouble(), each either a scalar or indexed over
  *   "NumAssets", containing the most each asset may grow over its baseline
  *   and the most it may shrink below it, i.e., \f$ -
  *   \mathrm{MaxDisinvestment}[i] \le x_i - \bar x_i \le
  *   \mathrm{MaxInvestment}[i] \f$, with the same baseline \f$ \bar x_i \f$
  *   as the costs; a MaxDisinvestment of 0 forbids disinvesting. Each entry
  *   is >= 0. They are optional: if one is not provided, its limits are +
  *   INF. The InvestmentBlock holding this InvestmentFunction makes them
  *   rows of its own [see set_variation_limits()].
  *
  * - The group "InnerBlock", containing the description of the inner Block.
 */

 void serialize( netCDF::NcGroup & group ) const override {
  serialize( group , get_nested_Block( 0 ) );
  }

/*--------------------------------------------------------------------------*/
 /// serialize this InvestmentFunction with the given inner Block
 /** As serialize( group ), but writing \p inner, if not nullptr, in the
  * group "InnerBlock". This is how InvestmentBlock writes the components it
  * has made out of the pieces of an inner Block: as the inner Block they
  * were read from. */

 void serialize( netCDF::NcGroup & group , const Block * inner ) const;

/**@} ----------------------------------------------------------------------*/
/*------- METHODS DESCRIBING THE BEHAVIOR OF THE InvestmentFunction --------*/
/*--------------------------------------------------------------------------*/
/** @name Methods describing the behavior of the InvestmentFunction
 *  @{ */

 /// compute the InvestmentFunction
 /** Writes the investment in the inner Block, if \p changedvars or if it
  * has not been written since the inner Block changed, gives its Solver the
  * parameters kept for it [see set_par()] and solves it. With \p
  * changedvars false and nothing changed since the last solve (the inner
  * Block, its Solver and the parameters of the latter), the status of the
  * last solve is returned without solving again, but only if it is a final
  * one (kOK, kUnbounded or kInfeasible): after a stop on a limit or an
  * error the Solver is asked again, as it is in BendersBFunction. */

 int compute( bool changedvars = true ) override;

/*--------------------------------------------------------------------------*/
 /// returns the value of the InvestmentFunction
 /** Returns the value \f$ \mathcal{F}( x ) \f$ in (1) of the class comments
  * computed by the last call to compute(), i.e., the cost of the investment
  * plus the operational cost \f$ Q( x ) \f$, which is the upper bound of the
  * Solver of the inner Block [see Solver::get_ub()] if its Objective is a
  * minimization one, and its lower bound otherwise, as in BendersBFunction:
  * the value of a solution, the mean of the values of its solutions for a
  * Solver giving several; whether it is an optimal value, a lower bound or an
  * estimate depends on that Solver [see the class comments]. After kOK, which
  * Solver.h allows only with both bounds finite and within the accuracy, a
  * bound the Solver does not give is the other one. If compute() has not
  * been called yet, or the last call found the investment outside the domain
  * (a linear constraint of the InvestmentBlock violated, or the inner Block
  * infeasible), or the Solver has no such bound, the value is
  * \f$ +\infty \f$ if the Objective of the inner Block is a minimization
  * one, and \f$ -\infty \f$ otherwise. */

 FunctionValue get_value( void ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns a lower estimate of the InvestmentFunction
 /** If the Objective of the inner Block is a minimization one, this is
  * get_value() with the lower bound of the Solver of the inner Block [see
  * Solver::get_lb()] in place of the value of its solution, which is above
  * it when the Solver has stopped before optimality, as in BendersBFunction:
  * \f$ -\infty \f$ if the Solver has no finite lower bound, save after kOK,
  * when it is get_value(); get_value() if the Objective is a maximization
  * one. */

 FunctionValue get_lower_estimate( void ) override {
  return( has_value() &&
	       ( get_inner_block_objective_sense() == Objective::eMin )
	     ? f_bound
	     : get_value() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns an upper estimate of the InvestmentFunction
 /** As get_lower_estimate(), with the upper bound of the Solver of the inner
  * Block and the two senses of its Objective exchanged. */

 FunctionValue get_upper_estimate( void ) override {
  return( has_value() &&
	       ( get_inner_block_objective_sense() == Objective::eMax )
	     ? f_bound
	     : get_value() );
  }

/*--------------------------------------------------------------------------*/
 /// returns the "constant term" of the InvestmentFunction

 FunctionValue get_constant_term( void ) const override;

/*--------------------------------------------------------------------------*/
 /// returns true only if this InvestmentFunction is convex
 /** Returns true if this InvestmentFunction has an inner Block, the sense of
  * the Objective of the inner Block is not maximization (an inner Block
  * whose Objective is not there yet counts as a minimization one), and
  * \f$ c_i + d_i \ge 0 \f$ for every asset \f$ i \f$, i.e., the cost of the
  * investment in (1) of the class comments is convex; false otherwise. The
  * convexity of the operational cost \f$ Q \f$ is also needed, which holds
  * if the inner Block is solved as a convex problem (e.g., its continuous
  * relaxation, or its Lagrangian Dual) and cannot be checked here [see the
  * class comments]: the answer is what the Solver of the
  * InvestmentFunction is told, and the linearizations are cuts (i.e., below
  * the function everywhere) only if \f$ Q \f$ is convex too. It is not
  * when the inner Block is a mixed-integer problem solved as such (whose
  * value function is not convex, but whose Solver gives no dual values, so
  * that compute() gives no linearization), and when a kappa constant
  * enters the Constraint of a component of a LagrangianDualSolver whose
  * Solver solves it as a mixed-integer problem (the Lagrangian Dual is then
  * not convex in the kappa). */

 bool is_convex( void ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns true only if this InvestmentFunction is concave
 /** Returns true if this InvestmentFunction has an inner Block, the sense of
  * the Objective of the inner Block is maximization, and
  * \f$ c_i + d_i \le 0 \f$ for every asset \f$ i \f$, i.e., the cost of the
  * investment in (1) of the class comments is concave; false otherwise. As
  * for is_convex(), the concavity of the operational cost cannot be checked
  * here. */

 bool is_concave( void ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns true only if this InvestmentFunction is linear
 /** Method that returns true only if this InvestmentFunction is linear. In
  * particular (and probably very rare) cases, this Function could be
  * linear. We do not attempt to find this out and this method simply returns
  * \c false. */

 bool is_linear( void ) override { return( false ); }

/*--------------------------------------------------------------------------*/
 /// tells whether a linearization is available

 bool has_linearization( bool diagonal = true ) override final;

/*--------------------------------------------------------------------------*/
 /// compute a new linearization for this InvestmentFunction

 bool compute_new_linearization( bool diagonal = true ) override;

/*--------------------------------------------------------------------------*/
 /// store a linearization in the global pool

 void store_linearization( Index name , ModParam issueMod = eModBlck )
  override final;

/*--------------------------------------------------------------------------*/

 bool is_linearization_there( Index name ) const override final {
  return( global_pool.is_linearization_there( name ) );
  }

/*--------------------------------------------------------------------------*/

 bool is_linearization_vertical( Index name ) const override final {
  return( global_pool.is_linearization_vertical( name ) );
  }

/*--------------------------------------------------------------------------*/
 /// stores a combination of the given linearizations
 /** This method creates a combination of the given set of linearizations,
  * with the given coefficients, and stores it into the global pool of
  * linearizations with the given name.
  *
  * InvestmentFunction can produce two types of linearizations: diagonal and
  * vertical ones. For a combination of linearizations to be valid, it must
  * satisfy one of the following two conditions:
  *
  * -# It is a combination involving only vertical linearizations, and each
  *    coefficient (multiplier) must be nonnegative (actually, greater than or
  *    equal to - #dblAAccMlt).
  *
  * -# It is a combination involving at least one diagonal linearization, each
  *    coefficient (multiplier) must be nonnegative (actually, greater than or
  *    equal to - #dblAAccMlt), and the sum of the coefficients of the
  *    diagonal linearizations must be approximately equal to 1:
  *
  *    \f$ | 1 - \sum_{ j \in D } \lambda_j | \le K \epsilon \f$, where
  *    \f$ \lambda_j \f$ are the coefficients, \f$ D \f$ is the set of the
  *    diagonal linearizations being combined, \f$ K \f$ is the number of
  *    linearizations being combined and \f$ \epsilon \f$ is #dblAAccMlt.
  *
  * In the first case, the resulting linearization is a vertical one, while in
  * the second case it is a diagonal linearization. If none of the above two
  * conditions are met, an exception is thrown. */

 void store_combination_of_linearizations(
			   c_LinearCombination & coefficients , Index name ,
			   ModParam issueMod = eModBlck ) override final;

/*--------------------------------------------------------------------------*/
 /// specify which linearization is "the important one"

 void set_important_linearization( LinearCombination && coefficients )
  override final {
  global_pool.set_important_linearization( std::move( coefficients ) );
  }

/*--------------------------------------------------------------------------*/
 /// return the combination used to form "the important linearization"

 c_LinearCombination & get_important_linearization_coefficients( void )
  const override final {
  return( global_pool.get_important_linearization_coefficients() );
  }

/*--------------------------------------------------------------------------*/
 /// delete the given linearization from the global pool of linearizations

 void delete_linearization( Index name ,
                            ModParam issueMod = eModBlck ) override final;

/*--------------------------------------------------------------------------*/

 void delete_linearizations( Subset && which , bool ordered = true ,
                             ModParam issueMod = eModBlck ) override final;

/*--------------------------------------------------------------------------*/

 void get_linearization_coefficients( FunctionValue * g ,
			 Range range = std::make_pair( 0 , Inf< Index >() ) ,
				      Index name = Inf< Index >() ) override;

/*--------------------------------------------------------------------------*/

 void get_linearization_coefficients( FunctionValue * g , c_Subset & subset ,
				      bool ordered = false ,
				      Index name = Inf< Index >() ) override;

/*--------------------------------------------------------------------------*/
 /// return the constant term of a linearization

 FunctionValue get_linearization_constant( Index name = Inf< Index >() )
  override final;

/*--------------------------------------------------------------------------*/
 /// sets a global lower bound on the value of the InvestmentFunction
 /** Sets a value that the InvestmentFunction is known to be not below at
  * any point, e.g., the minimum of the cost of the investment over the
  * bounds of the active Variable when the operational cost is
  * nonnegative; it is not checked, and it is returned as it is by
  * get_global_lower_bound(), as in BendersBFunction. The default
  * - Inf< FunctionValue >() means that none is known. */

 void set_global_lower_bound( FunctionValue lb ) { f_global_LB = lb; }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// returns the global lower bound given by set_global_lower_bound()

 FunctionValue get_global_lower_bound( void ) override {
  return( f_global_LB );
  }

/*--------------------------------------------------------------------------*/
 /// sets the phase one that gives the vertical linearizations
 /** Sets a C05Function \p f1 with the same active Variable as this one, in
  * the same order, whose value is nonnegative everywhere and zero exactly
  * where the inner Block of this InvestmentFunction is feasible, e.g., an
  * InvestmentFunction with no cost of the investment whose inner Block is
  * a copy of this one with the Constraint relaxed by nonnegative slacks and
  * an Objective minimizing their weighted sum, solved as a convex problem.
  *
  * When the inner Block is infeasible and its Solver gives no unbounded
  * dual direction (as a LagrangianDualSolver whose components are solved
  * by Solver that give none, or a Solver of convex QPs), or one out of
  * which no cut can be read, \p f1 is computed at the current point and its
  * diagonal linearization \f$ \alpha + g^\top x \f$, if it is positive
  * there, gives the vertical linearization \f$ \alpha + g^\top x \le 0
  * \f$: since \p f1 is convex and zero where the inner Block is feasible,
  * no such point violates it. This is the phase one of BendersBFunction
  * [see BendersBFunction::set_phase_one()], which reads it off the duals of
  * a copy of its own inner Block, while here the linearization of \p f1 is
  * already in the active Variable.
  *
  * \p f1 is not owned by this InvestmentFunction, it has to have what it
  * needs to be computed and it must outlive this InvestmentFunction;
  * nullptr, the default, means no phase one. */

 void set_phase_one( C05Function * f1 );

/*--------------------------------------------------------------------------*/
 /// returns a pointer to the Solver attached to the i-th sub-Block (if any)
 /** This method returns a pointer to the Solver attached to the i-th
  * sub-Block of this InvestmentFunction. The template parameter \p T
  * indicates the type of Solver whose pointer will be returned; its default
  * value is Solver. If
  *
  * - \p i is not an index corresponding to a sub-Block; or
  *
  * - the i-th sub-Block of this InvestmentFunction does not have a Solver
  *   attached to it; or
  *
  * - the Solver attached to the i-th sub-Block is not or does not derive from
  *   \p T
  *
  * then a nullptr is returned. Otherwise, a pointer of type \p T is
  * returned. */

 template< class T = Solver >
 inline T * get_solver( Index i ) const {
  if( v_Block.empty() )
   return( nullptr );

  if( i >= v_Block.front()->get_registered_solvers().size() )
   return( nullptr );
  return( dynamic_cast< T * >(
             * std::next( v_Block.front()->get_registered_solvers().begin() ,
                          i ) ) );
  }

/**@} ----------------------------------------------------------------------*/
/*-------- METHODS FOR READING THE DATA OF THE InvestmentFunction ----------*/
/*--------------------------------------------------------------------------*/
/** @name Reading the data of the InvestmentFunction
 * @{ */

 /// returns the indices of the assets that are subject to investment
 const std::vector< Index > & get_asset_indices( void ) const {
  return( v_asset_indices );
  }

/*--------------------------------------------------------------------------*/
 /// returns the types of the assets that are subject to investment

 const std::vector< AssetType > & get_asset_type( void ) const {
  return( v_asset_type );
  }

/*--------------------------------------------------------------------------*/
 /// returns the amount of the given asset currently installed in the system
 /** This function returns the amount of the given \p asset that is currently
  * installed in the system and, therefore, that is not subject to investment
  * costs.
  *
  * @param asset The index of an asset subject to investment.
  *
  * @return The amount of the given \p asset currently installed in the
  *         system. */

 double get_installed_quantity( Index asset ) const
 {
  if( v_installed_quantity.empty() )
   return( 0 );

  assert( asset < v_installed_quantity.size() );
  return( v_installed_quantity[ asset ] );
  }

/** @} ---------------------------------------------------------------------*/
/*-------------------- Methods for handling Modification -------------------*/
/*--------------------------------------------------------------------------*/
/** @name Methods for handling Modification
 *  @{ */

 void add_Modification( sp_Mod mod , Observer::ChnlName chnl = 0 ) override;

/**@} ----------------------------------------------------------------------*/
/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*--------------------------- PROTECTED METHODS ----------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Protected methods for printing
    @{ */

 /// print information about the InvestmentFunction on an ostream
 /** Protected method intended to print information about the
  * InvestmentFunction; it is virtual so that derived classes can print their
  * specific information in the format they choose. */

 void print( std::ostream &output ) override {
  output << "InvestmentFunction [" << this << "]"
         << " with " << get_num_active_var() << " active variables";
  }

/*--------------------------------------------------------------------------*/
 /// load the InvestmentFunction out of an input stream
 /** This method loads the InvestmentFunction out of an input stream. */

 void load( std::istream &input , char frmt = 0 ) override final;

/**@} ----------------------------------------------------------------------*/
/*--------------------------- PROTECTED FIELDS  ----------------------------*/
/*--------------------------------------------------------------------------*/

 VarVector v_x;  ///< the pointers to the active variables x

 std::vector< BlockSolverConfig * > v_BSC;
 ///< the clear()-ed BlockSolverConfig that configured each inner Block
 /**< For the inner Block, the clone of the BlockSolverConfig that has
  * actually been apply()-ed to it, kept clear()-ed: apply()-ing it removes
  * all and only the Solver that it has registered there [see
  * BlockSolverConfig::apply()], which is how the configuration is un-done
  * when the inner Block is released, replaced or destroyed. Empty if the
  * inner Block has not been BlockSolverConfig-ured. */

 bool f_blocks_are_updated = false;
 ///< indicates whether the sub-Blocks are updated

 int f_solver_status = 0;
 ///< the most recent status returned by the Solver of the sub-Block

 bool f_solver_changed = true;
 ///< whether the inner Block or its Solver changed since the last solve
 /**< Set by any Modification of the inner Block that is not ignored and by
  * a new ComputeConfig; compute( false ) returns the status of the last
  * solve without solving again only if this is false, the Solver is the
  * same [see f_last_solver], no parameter of it has changed [see f_CC] and
  * the status is final [see compute()]. */

 CDASolver * f_last_solver = nullptr;
 ///< the Solver of the inner Block at the last solve, nullptr if none

 ComputeConfig f_CC;
 ///< the parameters given to the Solver of the inner Block
 /**< A differential ComputeConfig with all the parameters of the Solver of
  * the inner Block that this InvestmentFunction has been given [see
  * set_par()], and the accuracy and the cutoffs in the units of the Solver:
  * compute() gives it to the Solver whenever it has changed [see
  * f_CC_changed] or the Solver is a new one, as LagBFunction does. A reset
  * of the parameters [see set_ComputeConfig()] empties it. */

 bool f_CC_changed = false;
 ///< whether f_CC has changed since it was last given to the Solver

 bool f_reset = false;
 ///< the parameters are being reset: those of the Solver are not kept

 FunctionValue f_global_LB = - Inf< FunctionValue >();
 ///< the global lower bound given by set_global_lower_bound()

 C05Function * f_phase_one = nullptr;
 ///< the phase one given by set_phase_one()

 bool f_diagonal_linearization_required = false;
 ///< indicates whether a diagonal linearization is required

 bool f_compute_linearization = true;
 ///< indicates whether a linearization must be computed

 FunctionValue AAccMlt;
 ///< maximum absolute error in the multipliers of a linear combination

 bool f_ignore_modifications = false; ///< ignore any Modification

 bool f_has_value = false;
 ///< the value of the Function was successfully computed

 bool f_at_beginning = false;
 ///< the handlers of eAtTheBeginning are running [see has_value()]

 bool f_has_diagonal_linearization = false;
 ///< a diagonal linearization is available

 bool f_has_farkas_linearization = false;
 ///< a vertical linearization out of an infeasibility certificate is available
 /**< Set when the inner Block is proved infeasible and its Solver hands out
  * the Farkas certificate of it. The coefficients of the cut are read off the
  * Block exactly as the diagonal ones are, the certificate being written in
  * the very place the optimal duals are; what tells the two apart is only
  * this, and the constant, which for a vertical linearization is not built
  * out of the value of the Function (there is none, the point being outside
  * the domain) but out of f_farkas_value below. */

 FunctionValue f_farkas_value = 0;
 ///< the value of the infeasibility certificate at the current point
 /**< The certificate reads \f$ \Phi( x ) = w^\top d + \sum_j r_j b_j( x )
  * \f$, with \f$ w \f$ the dual ray, \f$ r \f$ the Farkas-consistent reduced
  * costs and \f$ b \f$ the bounds; the inner Block is infeasible at \f$ x
  * \f$ exactly when \f$ \Phi( x ) > 0 \f$, and \f$ \Phi( x ) \le 0 \f$ is
  * the cut. \f$ \Phi \f$ is affine in the design, so the cut is written as
  * usual as \f$ \alpha + g^\top x \le 0 \f$, with \f$ g \f$ the
  * coefficients and \f$ \alpha = \Phi( x ) - g^\top x \f$. */

 double f_constraints_tolerance = 1.0e-6;
 ///< relative tolerance to declare feasible a linear constraint
 /**< Tolerance used in the relative-violation feasibility check performed
  * by constraints_are_satisfied(). The violation of a constraint is
  * divided by max(1, abs(rhs)) and compared against this tolerance. */

 void * f_id;  ///< the "identity" of the InvestmentFunction

 FunctionValue f_value;
 ///< the value of this InvestmentFunction after compute() is called

 FunctionValue f_bound;
 ///< f_value with the bound of the inner Solver in place of its value
 /**< The estimate of the value on the side opposite to that of the
  * solutions, i.e., the lower one for a minimization: out of it comes the
  * constant of the diagonal linearization. Infinite if the Solver has no
  * finite bound, save after kOK [see compute_pieces()]. */

 double f_abs_acc = std::numeric_limits< double >::quiet_NaN();
 ///< dblAbsAcc, NaN until set [see set_par( idx_type , double )]

 double f_up_cut = std::numeric_limits< double >::quiet_NaN();
 ///< dblUpCutOff, NaN until set [see set_par( idx_type , double )]

 double f_lw_cut = std::numeric_limits< double >::quiet_NaN();
 ///< dblLwCutOff, NaN until set [see set_par( idx_type , double )]

 std::vector< Index > v_asset_indices;
 ///< indices of the assets that are subject to investment

 std::vector< Index > v_asset_var_index;
 ///< maps each asset to its active variable
 /**< When empty (the default) the mapping is the identity: asset i uses the
  * i-th active variable. When set, v_asset_var_index[ i ] is the index of
  * asset i's variable among the active ones, letting several
  * InvestmentFunction share the same active variables while each invests
  * only in some of them. */

 std::vector< Index > v_asset_baseline_var_index;
 ///< maps each asset to the active variable providing its baseline
 /**< When empty (the default) the baseline of each asset is the
  * InstalledQuantity datum (single-period). When set,
  * v_asset_baseline_var_index[ i ] is the index (among the active variables)
  * of the variable whose value is asset i's baseline -- the multi-period
  * transition: the component of period t reads the design of period t-1.
  * See set_asset_baseline_variable_indices() and add_linear_term(). */

 /// inner Block provided from outside for the next deserialize(), if any
 /** Set (and reset) by deserialize( group , inner , issueMod ) only: while
  * it is non-null, deserialize() takes this as the inner Block instead of
  * creating one out of the "InnerBlock" sub-group. */

 Block * f_external_inner_block = nullptr;

 std::vector< AssetType > v_asset_type;
 ///< the type of each asset that is subject to investment

 std::vector< std::string > v_asset_setter_name;
 ///< the name of the setter of each asset, empty if the instance has none

 std::vector< std::string > v_asset_linearization_name;
 ///< the name of the getter of each asset, empty if the instance has none

 std::vector< int > v_asset_feasibility_cut;
 ///< whether the getter of each asset gives a feasibility cut, empty if
 ///< the instance does not say

 /// the assets that are written, and read back, by the same pair of methods
 /** The methods are resolved once out of the methods factory, so that nothing
  * during a solve depends on what they write into: they are called on the
  * UCBlock at the root of the inner Block, with the indices of all the
  * assets of the group at once [see update_blocks()]. */

 struct AssetGroup {

  std::string setter_name;         ///< the name of the setter
  std::string linearization_name;  ///< the name of the getter

  Block::FunctionType< Block::MF_dbl_sp , Block::Subset && , bool > * setter =
   nullptr;
  ///< writes the investment

  Block::QueryType< Block::MF_dbl_msp , Block::c_Subset & , bool > *
   linearization = nullptr;
  ///< reads the derivative back

  Block::QueryType< Block::MF_dbl_msp , Block::c_Subset & , bool > *
    direction_linearization = nullptr;
  ///< reads the coefficient of a feasibility cut back: linearization, save
  ///< for the copies of a unit

  Block::FunctionType< Block::MF_dbl_sp , Block::MF_dbl_sp , Block::Subset && ,
                       bool > * pair_setter = nullptr;
  ///< writes the two sizes of the units of a group of pairs, else nullptr

  Block::QueryType< Block::MF_dbl_msp , Block::MF_dbl_msp ,
                    Block::c_Subset & , bool > * pair_linearization = nullptr;
  ///< reads the two derivatives back, for a group of pairs, else nullptr

  bool feasibility_cut;
  ///< whether the getter gives a feasibility cut [see AssetFeasibilityCut]

  Subset assets;   ///< the assets of the group, among those of this Function
  Subset second_assets;  ///< in a group of pairs, the second size of each
  Subset indices;  ///< their indices in "Assets", what the methods are given
  bool ordered;    ///< whether indices is sorted
  };

 std::vector< AssetGroup > v_asset_groups;
 ///< the assets, by the pair of methods that write and read them

 bool f_methods_resolved = false;
 ///< whether v_asset_groups has been filled

 std::vector< AbstractPath > v_pieces;
 ///< the paths, relative to the inner Block, to the Blocks the investment is
 ///< written into and its linearization read from [see set_pieces()]

 bool f_derived_names = false;
 ///< whether the names of the methods of the assets are worked out of their
 ///< classes rather than given [see set_asset_names()]

 std::vector< double > v_linearization;
 ///< linearization associated with the most recent call to compute()

 std::vector< double > v_cost;
 ///< the cost of investing in one unit of each asset

 std::vector< double > v_disinvestment_cost;
 ///< the cost of disinvesting in one unit of each asset

 std::vector< double > v_max_investment;
 ///< the most each asset may grow over its baseline, + INF if empty

 std::vector< double > v_max_disinvestment;
 ///< the most each asset may shrink below its baseline, + INF if empty

 std::vector< double > v_installed_quantity;
 ///< amount of each asset currently installed in the system

 MultiVector v_A;
 ///< the coefficient matrix of the linear constraints

 RealVector v_constraints_lower_bound;
 ///< the lower bound of the linear constraints

 RealVector v_constraints_upper_bound;
 ///< the upper bound of the linear constraints

 ViolatedConstraint f_violated_constraint;
 ///< it indicates which linear constraint has been violated

 std::vector< std::vector< EventHandler > > v_events;
 ///< container of event handlers
 /**< v_events[ h ][ i ] contains the event handler of ID i for the event type
  * h. */

 std::string f_output_filename;
 ///< name of the file into which the variable and function values are output

/*--------------------------------------------------------------------------*/
/*--------------------- PRIVATE PART OF THE CLASS --------------------------*/
/*--------------------------------------------------------------------------*/

 private:

/*--------------------------------------------------------------------------*/
/*-------------------------- PRIVATE CLASSES -------------------------------*/
/*--------------------------------------------------------------------------*/

 /// A convenience class for representing the global pool of linearizations
 class GlobalPool {

 public:

  static constexpr auto NaN =
                           std::numeric_limits< FunctionValue >::quiet_NaN();

/*--------------------------------------------------------------------------*/

  GlobalPool() = default;

/*--------------------------------------------------------------------------*/

  virtual ~GlobalPool() {}

/*--------------------------------------------------------------------------*/
  /// de-serialize a GlobalPool out of the given netCDF::NcGroup
  /** De-serialize a GlobalPool out of the given netCDF::NcGroup; see
   * GlobalPool::serialize() for a description of the format.
   *
   * @param group a netCDF::NcGroup out of which the GlobalPool will be
   *        de-serialized. */

  void deserialize( const netCDF::NcGroup & group );

/*--------------------------------------------------------------------------*/
  /// serialize this GlobalPool into the given netCDF::NcGroup
  /** This function serializes this GlobalPool into the given
   * netCDF::NcGroup. The netCDF::NcGroup \p group will contain the following
   * data:
   *
   * - The dimension "InvestmentFunction_MaxGlob" containing 1 + the maximum
   *   active name in the global pool; this means that there can be only
   *   InvestmentFunction_MaxGlob nonempty entries in the global pool, and the
   *   largest possible name of an active entry is InvestmentFunction_MaxGlob
   *   - 1. This variable is optional. If it is not present then 0 (empty
   *   global pool) is assumed.
   *
   * - The variable "InvestmentFunction_Type", of type netCDF::NcByte and
   *   indexed over the dimension InvestmentFunction_MaxGlob, which contains
   *   the vector of booleans specifying the type (diagonal/vertical) of each
   *   linearization in the global pool. The i-th element of this vector
   *   indicates the type of the i-th linearization: if it is zero, then the
   *   linearization is vertical; otherwise, the linearization is
   *   diagonal. This variable is optional only if InvestmentFunction_MaxGlob
   *   == 0.
   *
   * - The variable "InvestmentFunction_Constants", of type netCDF::NcDouble
   *   and indexed over the dimension InvestmentFunction_MaxGlob, which
   *   contains the constants of the linearizations. This variable is optional
   *   only if InvestmentFunction_MaxGlob == 0.
   *
   * - The variable "InvestmentFunction_Coefficients", of type
   *   netCDF::NcDouble and indexed over the dimension
   *   "InvestmentFunction_Coefficients_Dim", which contains the coefficients
   *   of the linearizations whose constants (see the netCDF
   *   "InvestmentFunction_Constants" variable) are not NaN. This variable is
   *   optional only if InvestmentFunction_MaxGlob == 0 or there is no i such
   *   that InvestmentFunction_Constants[ i ] != NaN. Let I = {i_0, i_1, ...,
   *   i_k} be the set of indices such that InvestmentFunction_Constants[ i ]
   *   != NaN if and only if i in I and i_j < i_{j+1} for all j in {0, ...,
   *   k-1}. Then, the linearization coefficients associated with the
   *   linearization i_j in I is given by
   *
   *   ( InvestmentFunction_Coefficients[j*NumVar], ...,
   *     InvestmentFunction_Coefficients[(j+1)*NumVar - 1] ).
   *
   * - The dimension "InvestmentFunction_ImpCoeffNum" containing the number of
   *   coefficients of the important combination of linearizations. This
   *   dimension is optional. If it is not provided then 0 (no important
   *   linearization) is assumed.
   *
   * - The variable "InvestmentFunction_ImpCoeffInd", of type netCDF::NcInt
   *   and indexed over the dimension InvestmentFunction_ImpCoeffNum, which
   *   contains indices of the linearizations that are part of the important
   *   combination. This variable is optional only if
   *   InvestmentFunction_ImpCoeffNum == 0.
   *
   * - The variable "InvestmentFunction_ImpCoeffVal", of type netCDF::NcDouble
   *   and indexed over the dimension InvestmentFunction_ImpCoeffNum, which
   *   contains the coefficients of the important combination of
   *   linearizations. The variable is optional only if
   *   InvestmentFunction_ImpCoeffNum == 0.
   *
   * @param group a netCDF::NcGroup into which this GlobalPool will be
   *        serialized. */

  void serialize( netCDF::NcGroup & group ) const;

/*--------------------------------------------------------------------------*/
  /// clone the given GlobalPool into this one

  void clone( const GlobalPool & global_pool );

/*--------------------------------------------------------------------------*/
  /// clone the given GlobalPool into this one

  void clone( GlobalPool && global_pool );

/*--------------------------------------------------------------------------*/
  // resizes the global pool
  /** Resize the global pool to have the given \p size. It is important to
   * notice that
   *
   *         IF THE SIZE OF THE POOL IS BEING DECREASED, ANY LINEARIZATION
   *         WHOSE name IS GREATER THAN OR EQUAL TO THE GIVEN NEW size IS
   *         DESTROYED.
   *
   * @param size The size of the global pool.
   */

  void resize( Index size );

/*--------------------------------------------------------------------------*/
  /// returns the size of the global pool

  Index size( void ) const { return( linearization_constants.size() ); }

/*--------------------------------------------------------------------------*/
  /// returns true if and only if this GlobalPool contains no linearization

  bool empty( void ) const {
   return( std::all_of( linearization_constants.cbegin() ,
                        linearization_constants.cend() ,
                        []( const auto v ) { return( std::isnan( v ) ); } ) );
  }

/*--------------------------------------------------------------------------*/
  /// stores the given linearization constant and solution in the global pool
  /** This function stores the given linearization constant and solution into
   * the global pool under the given \p name. If the given \p name is invalid,
   * an exception is thrown. If a Solution is currently stored under the given
   * \p name, this Solution is destroyed.
   *
   * @param constant the value of the linearization constant.
   *
   * @param coefficients the coefficients of the linearization.
   *
   * @param name the name under which the linearization will be stored.
   *
   * @param diagonal indicates whether the linearization is a diagonal one. */

  void store( FunctionValue constant ,
              std::vector< FunctionValue > coefficients ,
              Index name , bool diagonal );

/*--------------------------------------------------------------------------*/
  /// tells if there is a linearization in this GlobalPool with the given name
  /** This method returns true if \p name is the index (name) of a
   * linearization currently in this GlobalPool. */

  bool is_linearization_there( Index name ) const;

/*--------------------------------------------------------------------------*/
 /// tells if the linearization in this GlobalPool with that name is vertical
 /** This method returns true if \p name is the index (name) of a vertical
  * linearization currently in this GlobalPool. */

  bool is_linearization_vertical( Index name ) const;

/*--------------------------------------------------------------------------*/
  /// returns the linearization constant stored under the given name
  /** This function returns the value of the linearization constant that is
   * stored under the given \p name. If the given \p name is invalid, an
   * exception is thrown.
   *
   * @param name the name of the desired constant.
   *
   * @return the value of the linearization constant that is stored under the
   *         given \p name. */

  FunctionValue get_linearization_constant( Index name ) const
  {
   if( name < size() )
    return( linearization_constants[ name ] );

   throw( std::invalid_argument
          ( "InvestmentFunction::GlobalPool::get_linearization_constant: "
            "linearization with name " + std::to_string( name ) +
            " does not exist." ) );
   }

/*--------------------------------------------------------------------------*/
  /// sets the linearization constant under the given name
  /** This function sets the value of the linearization constant under the
   * given \p name. If the given \p name is invalid, an exception is thrown.
   *
   * @param constant the value of the linearization constant to be stored.
   *
   * @param name the name under which the constant will be stored. */

  void set_linearization_constant( FunctionValue constant , Index name )
  {
   if( name >= size() )
    throw( std::invalid_argument
           ( "InvestmentFunction::GlobalPool::set_linearization_constant: "
             "linearization with name " + std::to_string( name ) +
             " does not exist." ) );

   linearization_constants[ name ] = constant;
   }

/*--------------------------------------------------------------------------*/
  /// invalidates all linearizations
  /** This function invalidates all linearizations, by setting NaN to each
   * linearization constant currently stored. This means that any
   * linearization previously computed may no longer be valid. The
   * linearizations, however, remain stored in this global pool. If they
   * should be destroyed, explicit calls to delete_linearization() must be
   * made. */

  void invalidate( void ) {
   linearization_constants.assign( linearization_constants.size() , NaN );
   }

/*--------------------------------------------------------------------------*/
  /// moves the constants of the diagonal linearizations by \p shift
  /** Adds \p shift to the constant of every diagonal linearization, which
   * is what a function moved by \p shift everywhere asks of them, and
   * returns their names; the vertical ones, which say where the function
   * is finite, are left as they are. */

  Subset shift_diagonal( FunctionValue shift ) {
   Subset names;
   for( Index i = 0 ; i < size() ; ++i )
    if( is_diagonal[ i ] && ( ! std::isnan( linearization_constants[ i ] ) ) )
     {
     linearization_constants[ i ] += shift;
     names.push_back( i );
     }
   return( names );
   }

/*--------------------------------------------------------------------------*/

  void set_important_linearization( LinearCombination && coefficients ) {
   important_linearization_lin_comb = std::move( coefficients );
   }

/*--------------------------------------------------------------------------*/
  /// return the combination used to form "the important linearization"

  c_LinearCombination & get_important_linearization_coefficients() const {
   return( important_linearization_lin_comb );
   }

/*--------------------------------------------------------------------------*/
  /// stores a combination of the linearizations that are already stored
  /** This method creates a linear combination of a given set of
   * linearizations (specified by \p linear_combination) and stores it into
   * the global pool of linearizations with the given \p name (which must be
   * an integer between 0 and size() - 1). If \p linear_combination is empty,
   * an exception is thrown. If any of the names in the given \p
   * linear_combination is invalid, an exception is thrown. If the given \p
   * name is invalid, an exception is thrown.
   *
   * @param linear_combination the LinearCombination containing the names of
   *        the linearizations and their respective coefficients in the
   *        combination.
   *
   * @param name the name under which the combination of linearizations will
   *        be stored.
   *
   * @param AAccMlt the maximum absolute error in the multipliers. */

  void store_combination_of_linearizations(
				  c_LinearCombination & linear_combination ,
				  Index name , FunctionValue AAccMlt );

/*--------------------------------------------------------------------------*/
  /// deletes the linearization with the given name
  /** This function deletes the linearization with the given \p name. If the
   * given \p name is invalid, an exception is thrown.
   *
   * @param name the name of the linearization to be deleted. */

  void delete_linearization( Index name );

/*--------------------------------------------------------------------------*/
  /// deletes the linearizations with the given names
  /** This function deletes the linearizations with the given names given in
   * \p which. If any given name is invalid, an exception is thrown.
   *
   * @param which the names of the linearizations that must be deleted.
   */
  void delete_linearizations( Subset & which , bool ordered );

/*--------------------------------------------------------------------------*/

  void get_linearization_coefficients( FunctionValue * g , Range range ,
                                       Index name ) const;

/*--------------------------------------------------------------------------*/

  void get_linearization_coefficients( FunctionValue * g , c_Subset & subset ,
                                       const bool ordered , Index name )
   const;

/*--------------------------------------------------------------------------*/
  /// takes the removed active Variable out of the stored linearizations
  /** Takes out of each stored linearization of \p num_active coefficients
   * those of the active Variable in \p removed, ordered; a deleted one has
   * none [see InvestmentFunction::remove_variables()]. */

  void remove_variables( const Subset & removed , Index num_active );

/*--------------------------------------------------------------------------*/

 private:

  std::vector< FunctionValue > linearization_constants;
  ///< linearization constants

  std::vector< std::vector< FunctionValue > > linearization_coefficients;
  ///< linearization coefficients

  LinearCombination important_linearization_lin_comb;
  ///< the linear combination of the important linearization

  std::vector< bool > is_diagonal;
  ///< indicates whether a linearization is diagonal

 }; // end( class( GlobalPool ) )

/*--------------------------------------------------------------------------*/
/*-------------------------- PRIVATE METHODS -------------------------------*/
/*--------------------------------------------------------------------------*/
 /// returns the active variable that asset \p i invests in
 /** Index of asset \p i's variable among the active ones. With no mapping set
  * (the common case) it is the identity: asset i uses the i-th active
  * variable. See set_asset_variable_indices(). */

 Index asset_var( Index i ) const {
  return( v_asset_var_index.empty() ? i : v_asset_var_index[ i ] );
  }

/*--------------------------------------------------------------------------*/
 /// throws if an index in \p indices is not that of an active Variable
 /** Throws std::logic_error if an index in \p indices is not smaller than
  * the number \p n of active Variable; the message is \p what followed by
  * the index and by why it is out of range. */

 static void check_indices( const std::vector< Index > & indices , Index n ,
                            const std::string & what );

/*--------------------------------------------------------------------------*/
 /// resolves, for each asset, the methods that write and read it
 /** Resolves out of the methods factory the two methods that each asset
  * names [see "AssetSetter" in serialize()], and puts together the assets
  * naming the same ones [see AssetGroup], so that nothing during a solve has
  * to know what they write into. An instance that does not name them has
  * them worked out here, out of "AssetType" and out of the names that the
  * class of each unit registers.
  *
  * Called at the end of deserialize(), when the inner Block has pieces, and
  * else, or after a new inner Block, the first time the Blocks are updated,
  * before the first solve: a name that the methods factory does not have
  * makes it throw, naming the asset. The assets of type 0 and 2 on the same
  * unit form a pair and go in a group of their own, written and read back
  * with the two-span
  * forms of their methods [see "AssetSetter" in serialize()]. */

 void resolve_asset_methods( void );

/*--------------------------------------------------------------------------*/
 /// writes the current values of the x variables into the inner Block
 /** Calls the setter of each group of assets [see AssetGroup] on each piece
  * of the inner Block [see get_piece()], with the values of the x variables
  * of its assets. */

 void update_blocks( void );

/*--------------------------------------------------------------------------*/
 /// sends a nuclear modification, invalidates the global pool
 /** Besides sending a "nuclear modification" for Function, it also
  * invalidates the global pool and declares that the Constraint of the
  * sub-Block are not updated.
  *
  * @param chnl the name of the channel to which the Modification should be
  *        sent. */

 void send_nuclear_modification( const Observer::ChnlName chnl = 0 );

/*--------------------------------------------------------------------------*/
 /// the Solver of the inner Block, the first one registered there
 /** Returns the first Solver registered in the inner Block, which solves it
  * as a whole (all the scenarios at once, for a TwoStageStochasticBlock), as
  * a CDASolver, or nullptr if there is none or it is not one. */

 CDASolver * get_inner_solver( void ) const;

/*--------------------------------------------------------------------------*/
 /// the Block of the \p i-th piece
 /** Returns the Block into which the investment is written, and from which
  * its linearization is read, of the \p i-th piece of the inner Block [see
  * v_pieces], in \p root, the inner Block or a twin of it [see
  * Solver::get_solution_Block()], nullptr meaning the inner Block. */

 Block * get_piece( Index i , Block * root = nullptr ) const;

/*--------------------------------------------------------------------------*/
 /// sets the pieces of the inner Block, and the names they need
 /** Sets v_pieces as the inner Block is: a path to each Block of the class
  * of the methods of the assets the inner Block is made of [see
  * find_pieces()], through the Function of the Objective of its Blocks that
  * are Blocks too, or to the inner Block itself if it is not made of them.
  * Then it works out the names of the methods of the assets, if the
  * instance gives none [see set_asset_names()]. */

 void set_pieces( void );

/*--------------------------------------------------------------------------*/
 /// the class of the methods of the assets
 /** The part before "::" of the name of the first setter, or "UCBlock",
  * the class of the names set_asset_names() works out, if the instance
  * gives none. */

 std::string asset_class( void ) const {
  return( class_of( v_asset_setter_name ) );
  }

/*--------------------------------------------------------------------------*/
 /// the class of the methods named in \p setters [see asset_class()]

 static std::string class_of( const std::vector< std::string > & setters );

/*--------------------------------------------------------------------------*/

 public:

 /// the Blocks of class \p cls that \p root is made of
 /** Appends to \p pieces \p root itself, if it is of class \p cls, or else
  * the Blocks of that class that every sub-Block of \p root is made of in
  * turn, in order: those a Block of a different class is made of only if
  * every one of its sub-Blocks is of class \p cls or is made of them. This
  * is how a stochastic Block holds its scenarios, each a copy of the same
  * Block, whatever its class. If \p through_functions, the Function of
  * the Objective of a Block counts as one of its sub-Blocks when it is a
  * Block too (say, a BendersBFunction, whose inner Block is a stage of a
  * multi-stage problem): its pieces are those the Function is evaluated on,
  * into which the investment is written, but which are not separate
  * problems. Returns false, appending nothing, if \p root is not made of
  * Blocks of class \p cls only. */

 static bool find_pieces( Block * root , const std::string & cls ,
                          std::vector< Block * > & pieces ,
                          bool through_functions = false );

/*--------------------------------------------------------------------------*/
 /// the class of the methods of the assets of the function in \p group
 /** As asset_class() would give it once \p group is deserialized. */

 static std::string asset_class( const netCDF::NcGroup & group );

/*--------------------------------------------------------------------------*/


 private:

/*--------------------------------------------------------------------------*/
 /// works out the names of the methods of the assets the instance does not
 /// name
 /** If the instance gives no "AssetSetter", the names are worked out of
  * the class of each asset, and kept in v_asset_setter_name and
  * v_asset_linearization_name: "UCBlock::resize_line" and
  * "UCBlock::get_resize_line_linearization" for a line, and for a unit
  * "UCBlock::resize_unit" and "UCBlock::get_resize_unit_linearization" if
  * its class registers "<class>::resize", "UCBlock::replicate" and
  * "UCBlock::get_replicate_linearization" otherwise; the second size of a
  * unit takes the names of its first. The class of unit u is that of the
  * u-th sub-Block of
  * the first piece, where a UCBlock has its units. Does nothing until both
  * the assets and the inner Block are there, and works the names out again
  * whenever the inner Block changes; serialize() writes only the names the
  * instance gave. */

 void set_asset_names( void );

/*--------------------------------------------------------------------------*/
 /// the number of sub-Blocks that carry the investment
 /** The investment is here-and-now, hence the same in all the sub-Blocks
  * that carry it: this is how many they are, one for a plain UCBlock, one
  * per scenario for a TwoStageStochasticBlock, one per stage for a
  * multi-stage Block. Writing the investment and reading the linearization
  * back have to run over exactly the same set, or the value and its
  * linearization stop describing the same function. */

 Index get_number_investment_sub_blocks( void ) const;

/*--------------------------------------------------------------------------*/
 /// reset the BlockConfig of the inner Block to the default one

 void set_default_inner_Block_BlockConfig();

/*--------------------------------------------------------------------------*/
 /// reset the BlockSolverConfig of the inner Block to the default one

 void set_default_inner_Block_BlockSolverConfig();

/*--------------------------------------------------------------------------*/
 /// applies \p bc to every piece of the inner Block, or resets them
 /** Applies \p bc, as it is, to every piece of the inner Block [see
  * get_piece()], i.e., to every UCBlock that carries the investment, where
  * UCBlock::get_replicate_linearization() reads the BlockSolverConfig of
  * the copy of a unit with no copies in the extra Configuration of the
  * BlockConfig. If \p bc is nullptr, each piece is configured to its
  * default configuration, by a cleared BlockConfig. A piece that is not
  * there is an error when \p bc is given, and is skipped otherwise. */

 void set_unit_BlockConfig( BlockConfig * bc );

/*--------------------------------------------------------------------------*/
 /// remove the Solver that this InvestmentFunction registered in the Blocks
 /** Applies to the inner Block the clear()-ed BlockSolverConfig that
  * configured it [see v_BSC], i.e., un-registers and deletes all and only
  * the Solver that this InvestmentFunction has registered there, leaving any
  * other one alone; does nothing if the inner Block has not been
  * BlockSolverConfig-ured. */

 void unconfigure_inner_Block_Solver();

/*--------------------------------------------------------------------------*/
 /// reset the configuration of the inner Block to the default one
 /** Reset both the BlockConfig and the BlockSolverConfig of the inner Block
  * to the default ones. */

 void set_default_inner_Block_configuration( void ) {
  set_default_inner_Block_BlockSolverConfig();
  set_default_inner_Block_BlockConfig();
  }

/*--------------------------------------------------------------------------*/

 int get_inner_block_objective_sense() const;

/*--------------------------------------------------------------------------*/
 /// removes the active Variable in \p removed and the assets sized by them
 /** \p removed is ordered and holds valid indices of active Variable. An
  * asset goes with the active Variable that sizes it [see
  * v_asset_var_index], and all of its data with it, in every vector indexed
  * by asset; the Variable of the assets that stay, and their baselines, are
  * moved to their new positions. An asset that stays cannot lose its
  * baseline: that is refused, before anything is changed.
  *
  * Removing a Variable is fixing it to 0, as for any strongly
  * quasi-additive Function: the investment in the assets that go is
  * written as 0 in the inner Block, where it stays, and the returned shift
  * is the value of the function without them minus its value with them at
  * 0, i.e., minus w times the cost of their investment at 0, w the weight
  * of the inner Block [see scale_diagonal_by_weight()]. The constants of
  * the diagonal linearizations of the global pool move by the shift. If it
  * is not known (an asset whose baseline is an active Variable that stays,
  * so that its cost at 0 depends on it, or an investment that cannot be
  * written) the shift is NaN, and the global pool is emptied. */

 FunctionValue remove_actives( const Subset & removed );

/*--------------------------------------------------------------------------*/
 /// prepares the linearization for a new simulation

 void reset_linearization();

/*--------------------------------------------------------------------------*/
 /// the value of the infeasibility certificate at the current point
 /** Sums the certificate over the whole inner Block, rows and bounds alike,
  * reading each multiplier where the Solver has just written it and each
  * right-hand side and bound where it stands. Nothing here has to know which
  * of them carry the design: the design-dependent terms make the coefficients
  * of the cut, which are read separately, and what is wanted here is the
  * value of the whole, out of which the constant follows. The multiplier of
  * a bound of a ColVariable that is no Constraint is worked out of the others.
  *
  * It is the number the solvers already compute, FARKASPROOF in Gurobi and
  * the second output of CPXdualfarkas in CPLEX, and throw away; recomputing
  * it costs a sweep of the model, and is what keeps the cut available on the
  * solvers that do not hand it out. */

 FunctionValue compute_farkas_value( void );

/*--------------------------------------------------------------------------*/
 /// adds to the linearization what is read on the \p i-th piece
 /** This function adds to v_linearization the derivatives read on the \p
  * i-th piece of the inner Block [see get_piece()], whose solution the
  * Solver of the inner Block has just found: it writes that solution in the
  * inner Block, with the first piece, then reads it on each.
  *
  * @param i The index of the piece.
  *
  * @param direction If true, what the sub-Block holds is an unbounded dual
  *        direction rather than an optimal dual solution: it is already in
  *        place, so it is not asked for again, and no primal solution is
  *        asked for either, there being none. Only the coefficients that are
  *        read out of the duals alone are then available, so an asset whose
  *        getter gives no feasibility cut [see "AssetFeasibilityCut" in
  *        serialize()] makes this throw. */

 void update_linearization( Index i , bool direction = false );

/*--------------------------------------------------------------------------*/
 /// returns the value of the i-th active variable

 double get_var_value( Index i ) const { return( v_x[ i ]->get_value() ); }

/*--------------------------------------------------------------------------*/
 /// returns the investment cost of the i-th asset

 double get_cost( Index i ) const
 {
  if( i < v_cost.size() )
   return( v_cost[ i ] );

  return( 0 );
  }

/*--------------------------------------------------------------------------*/
 /// returns the disinvestment cost of the i-th asset

 double get_disinvestment_cost( Index i ) const
 {
  if( i < v_disinvestment_cost.size() )
   return( v_disinvestment_cost[ i ] );

  return( 0 );
  }

/*--------------------------------------------------------------------------*/
 /// compute the InvestmentFunction with an inner Block made of pieces
 /** The investment is written into each piece [see set_pieces()], the
  * inner Block is solved by its Solver, and value and linearization are
  * read off it. If the Solver gives its result as the mean of the solutions
  * of several problems [see ThinComputeInterface::eEverySolution], as the
  * simulations of the scenarios of a policy, the linearization is read out
  * of each of them, in the Block holding it [see
  * Solver::get_solution_Block()], and is the mean of what is read. */

 int compute_pieces( bool changedvars );

/*--------------------------------------------------------------------------*/
 /// reads the certificate of infeasibility of the inner Block, if any
 /** With the inner Block proved infeasible by \p solver, reads the vertical
  * linearization out of its unbounded dual direction, if it has one and a
  * linearization is asked for, and sets f_has_farkas_linearization if the
  * certificate is positive at the current point [see
  * compute_farkas_value()]. An error while reading is printed, and leaves
  * no linearization; a direction with the Objective in it, out of which no
  * certificate can be read, makes this throw. */

 void read_farkas_linearization( CDASolver * solver );

/*--------------------------------------------------------------------------*/
 /// scales the diagonal value and linearization by the component weight
 /** The weight is that of the Objective of the inner Block [see
  * Block::get_objective_weight()], which the Solver registered on the inner
  * Block does not apply. Applied at the end of each compute() path, where
  * f_value, f_bound and
  * v_linearization (the diagonal value/subgradient) are finalized. The
  * vertical (feasibility) linearization built from v_A is weight-invariant
  * (the domain { x : l <= A x <= u } does not change under a positive scale)
  * and is deliberately NOT touched here. f_bound and
  * v_linearization must be scaled together to keep the diagonal constant
  * alpha = f_bound - <v_linearization,x> equal to w * alpha. */

 void scale_diagonal_by_weight() {
  const auto w = v_Block.front()->get_objective_weight();
  if( w == 1.0 )
   return;
  f_value *= w;
  f_bound *= w;
  for( auto & c : v_linearization )
   c *= w;
  }

/*--------------------------------------------------------------------------*/
 /// adds the (dis)investment linear term of every asset at the current point
 /** The single home of the transition-cost math, shared by the three
  * compute_*() paths (which only differ in the accumulators they pass in):
  * for each asset i, with  d = x - baseline , adds to \p value the cost
  * max( c+ d , -c- d )  and writes its subgradient into \p linearization.
  * The baseline is the value of the baseline variable when one is declared
  * (multi-period, see set_asset_baseline_variable_indices()), the
  * InstalledQuantity datum otherwise (single-period).
  *
  * With a variable baseline the cost is a function of BOTH variables, so the
  * subgradient has TWO entries: ( +c+ , -c+ ) for d > 0 and ( -c- , +c- )
  * for d < 0, on (asset variable, baseline variable) respectively; without
  * the mirrored entry the cut would look valid without being a subgradient.
  * At the kink d == 0 the first branch yields ( +c+ , -c+ ), inside the
  * subdifferential [ -c- , c+ ], which is not empty when c+ + c- >= 0, the
  * condition for the cost to be convex [see is_convex()]: of the cuts there,
  * it is the tightest over the sizes not below the baseline, the only ones
  * there are when the baseline is the lower bound of the size. */

 void add_linear_term( double & value ,
                       std::vector< double > & linearization ) const
 {
  const bool var_baseline = ! v_asset_baseline_var_index.empty();

  for( Index i = 0 ; i < v_asset_indices.size() ; ++i ) {

   const auto var_index = asset_var( i );
   const auto x = get_var_value( var_index );
   const auto baseline = var_baseline ?
    get_var_value( v_asset_baseline_var_index[ i ] ) :
    get_installed_quantity( i );

   if( x >= baseline ) {
    // an investment is being made in asset i (d == 0 falls here)
    const auto cost = get_cost( i );
    value += cost * ( x - baseline );
    linearization[ var_index ] += cost;
    if( var_baseline )
     linearization[ v_asset_baseline_var_index[ i ] ] -= cost;
    }
   else {
    // a disinvestment is being made in asset i
    const auto disinvestment_cost = get_disinvestment_cost( i );
    value += disinvestment_cost * ( baseline - x );
    linearization[ var_index ] -= disinvestment_cost;
    if( var_baseline )
     linearization[ v_asset_baseline_var_index[ i ] ] += disinvestment_cost;
    }
   }
  }

/*--------------------------------------------------------------------------*/
 /// dense vertical linearization (gradient of the violated constraint)
 /** The single home of the vertical (feasibility) cut, read by
  * current_linearization(). Per-asset semantics of
  * the implicit constraints: column j of v_A belongs to ASSET j (as the
  * netCDF format declares, NumConstraints x NumAssets) and lands on that
  * asset's variable asset_var( j ); every other entry is zero. */

 void vertical_linearization( std::vector< double > & vec ) const {
  assert( f_violated_constraint.first < v_A.size() );
  const double sign = ( f_violated_constraint.second == eLHS ) ? -1 : 1;
  const auto & row = v_A[ f_violated_constraint.first ];
  vec.assign( v_x.size() , 0.0 );
  for( Index j = 0 ; j < row.size() ; ++j )
   vec[ asset_var( j ) ] += sign * row[ j ];
  }

/*--------------------------------------------------------------------------*/
 /// the coefficients of the linearization just computed
 /** v_linearization for a diagonal linearization, or for the vertical one
  * out of the certificate of infeasibility; otherwise the vertical one of
  * the violated linear constraint, written into \p scratch [see
  * vertical_linearization()]. Shared by the
  * get_linearization_coefficients() flavours and store_linearization(). */

 const std::vector< double > & current_linearization(
                                    std::vector< double > & scratch ) const {
  if( f_diagonal_linearization_required || f_has_farkas_linearization )
   return( v_linearization );
  vertical_linearization( scratch );
  return( scratch );
  }

/*--------------------------------------------------------------------------*/
 /// fire all event handlers registered for the given event \p type

 void handle_events( int type ) const;

/*--------------------------------------------------------------------------*/
 /// adds the derivatives read on one piece to \p linearization
 /** Calls the getter of each group of assets [see AssetGroup] on the \p
  * i-th piece [see get_piece()] in \p root, and adds what it answers to the
  * coefficients of the x variables of the assets of the group.
  *
  * @param direction Whether the duals are those of an unbounded dual
  *        direction [see update_linearization()]: then a group whose getter
  *        gives no feasibility cut makes this throw. */

 void add_asset_linearization( Index i ,
                               std::vector< double > & linearization ,
                               bool direction = false ,
                               Block * root = nullptr );

/*--------------------------------------------------------------------------*/
 /// issues a C05FunctionMod about linearizations of the global pool
 /** Issues, if and how \p issueMod says [see Observer::make_par()], a
  * C05FunctionMod of the given \p type about the linearizations of the
  * global pool whose names are in \p which. */

 void issue_pool_mod( int type , Subset && which , ModParam issueMod );

/*--------------------------------------------------------------------------*/
 /// issues the C05FunctionMod of a global pool replaced by put_State()
 /** Tells the Observer, if any, that the linearizations of the global pool
  * have all been removed, unless \p was_empty, and that those now in it
  * have been added. */

 void issue_State_mods( bool was_empty );

/*--------------------------------------------------------------------------*/
 /// the index that a parameter has for the Solver of the inner Block
 /** The index for the Solver of the inner Block of the int, double, string,
  * vector-of-int, vector-of-double and vector-of-string parameter \p par
  * of this InvestmentFunction, as set_par() says, or Inf< idx_type >() if
  * it is not one of the Solver. */

 static idx_type inner_int_par( idx_type par );
 static idx_type inner_dbl_par( idx_type par );
 static idx_type inner_str_par( idx_type par );
 static idx_type inner_vint_par( idx_type par );
 static idx_type inner_vdbl_par( idx_type par );
 static idx_type inner_vstr_par( idx_type par );

/*--------------------------------------------------------------------------*/
 /// the name that a parameter has for the Solver of the inner Block
 /** The name for the Solver of the inner Block of the parameter \p par of
  * this InvestmentFunction, whose index for it is \p ipar [see
  * inner_int_par()]: those of ThinComputeInterface and those that are
  * mapped on a parameter of Solver or CDASolver have a name without the
  * Solver, while one of the :Solver itself needs the Solver, and without
  * it this throws std::invalid_argument. */

 std::string inner_int_name( idx_type par , idx_type ipar ) const;
 std::string inner_dbl_name( idx_type par , idx_type ipar ) const;
 std::string inner_par_name( idx_type ipar , char type ) const;

/*--------------------------------------------------------------------------*/
 /// keeps a parameter for the Solver of the inner Block [see f_CC]

 template< class T >
 void add_par( std::string && name , T && value ) {
  if( f_CC.set_par( std::move( name ) , std::forward< T >( value ) ) )
   f_CC_changed = true;
  }

/*--------------------------------------------------------------------------*/
 /// gives the Solver of the inner Block its parameters [see f_CC]
 /** Adds to f_CC the accuracy and the cutoffs in the units of \p solver
  * [see set_par( idx_type , double )], and gives f_CC to \p solver if it
  * has changed or if \p solver is not the one of the last solve. */

 void push_parameters( CDASolver * solver );

/*--------------------------------------------------------------------------*/
 /// adds to f_CC the accuracy and the cutoffs in the units of the Solver
 /** Adds to f_CC the accuracy and the cutoffs in the units of the Solver
  * of the inner Block. */

 void add_scaled_parameters( void );

/*--------------------------------------------------------------------------*/
 /// the linear term l of the value w ( v + l ) at the current point
 /** Returns the linear term l of the value w ( v + l ) of the
  * InvestmentFunction at the current point, v being the optimal value of
  * the inner Block [see add_linear_term()]. */

 FunctionValue inner_linear_term( void ) const;

/*--------------------------------------------------------------------------*/
 /// writes NaN as the dual value of every Constraint of the inner Block
 /** Every Constraint of the inner Block, its sub-Blocks included, that is
  * not relaxed gets NaN as its dual value, before the Solver of the inner
  * Block is asked for its dual solution or its dual direction: a dual value
  * that the Solver does not write (as a LagrangianDualSolver does with the
  * Constraint of a component whose Solver gives no dual values) stays
  * NaN, and a linearization that reads it is NaN, which
  * add_asset_linearization() refuses, instead of being made of the dual
  * values of another evaluation. */

 void forget_inner_duals( void );

/*--------------------------------------------------------------------------*/
 /// the vertical linearization of the phase one [see set_phase_one()]
 /** Computes the phase one at the current point and, if its diagonal
  * linearization is positive there, makes it the vertical linearization of
  * this InvestmentFunction, setting f_has_farkas_linearization. */

 void phase_one_cut( void );

/*--------------------------------------------------------------------------*/
 /// the exact shift of the value for a Modification of the inner Block
 /** The shift of the value of this InvestmentFunction for \p mod if it is
  * known exactly, i.e., if \p mod is a FunctionMod with a finite shift()
  * (say, a changed constant) of the Function of the Objective of a Block of
  * the inner Block reached without passing through a Function: that
  * shift() times the weights of the Objective of the Blocks on the way
  * from there to the inner Block, both included [see get_constant_term()].
  * NaN otherwise. */

 FunctionValue exact_shift( const Modification & mod ) const;

/*--------------------------------------------------------------------------*/
 /// writes a zero investment in the assets that go, and gives the shift
 /** Writes 0 in the pieces of the inner Block as the investment of the
  * assets in \p assets, ordered, whose active Variable are those in \p
  * removed, and returns the shift of the value of the InvestmentFunction
  * without them with respect to its value with them at 0 [see
  * remove_actives()], or NaN if it is not known. */

 FunctionValue zero_investment( const Subset & assets ,
                                const Subset & removed );

/*--------------------------------------------------------------------------*/
 /// prints a message, one at a time when the components run in parallel

 static void report( const std::string & message );

/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;  // insert InvestmentFunction in the Block factory

/*--------------------------------------------------------------------------*/
/*---------------------------- PRIVATE FIELDS  -----------------------------*/
/*--------------------------------------------------------------------------*/

 /// global pool of linearizations
 GlobalPool global_pool;

 /// name of the netCDF sub-group containing the inner Block
 inline static const std::string BLOCK_NAME = "InnerBlock";

/*--------------------------------------------------------------------------*/
/*---------------------------- PRIVATE METHODS  ----------------------------*/
/*--------------------------------------------------------------------------*/
 /// returns the value of the i-th linear constraint
 /** This function returns the value of the i-th linear constraints, i.e.,
  * a_i'x.
  *
  * @param i The index of a linear constraint.
  *
  * @return the value of the i-th constraint. */

 double compute_linear_constraint_value( Index i ) const;

/*--------------------------------------------------------------------------*/
 /// returns true if and only if the unverified constraints are satisfied
 /** This function returns true if and only if the linear constraints that
  * have not been verified by a previous call to this function are satisfied,
  * considering the current values of the active Variable of this
  * InvestmentFunction.
  *
  * The linear constraints are verified in order, from the first one to the
  * last one. Whenever a violated constraint is found, this function returns
  * false and the remaining constraints are not verified. If this function is
  * invoked again (before a new call to compute() is made), then only the
  * remaining (unverified) constraints are verified and, again, up until the
  * first violated constraints is found.
  *
  * @return true if and only if the unverified linear constraints are
  *         satisfied. */

 bool constraints_are_satisfied( void );

/*--------------------------------------------------------------------------*/
 /// returns the worst possible value for this InvestmentFunction
 /** Thus function returns the worst possible value for this
  * InvestmentFunction, which is +Inf if the sense of the Objective of the
  * inner Block is minimization (Objective::eMin) and -Inf otherwise.
  *
  * @return +Inf if the sense of the Objective of the inner Block is
  *         Objective::eMin and -Inf otherwise. */

 /// whether the value is known and of the current compute()
 [[nodiscard]] bool has_value( void ) const {
  return( f_has_value && ( ! f_at_beginning ) );
  }

 FunctionValue worst_value( void ) const
 {
  if( get_inner_block_objective_sense() == Objective::eMin )
   return( Inf< FunctionValue >() );

  return( -Inf< FunctionValue >() );
  }

/*--------------------------------------------------------------------------*/
 /// output the values of the active Variable of this InvestmentFunction
 /** This function appends the current values of the active Variable of this
  * InvestmentFunction into the file whose name is given by the parameter
  * #strOutputFilename (if this name is not empty). */

 void output_variable_values( void ) const;

/*--------------------------------------------------------------------------*/
 /// output the current value of this InvestmentFunction
 /** This function appends the value of this InvestmentFunction into the file
  * whose name is given by the parameter #strOutputFilename (if this name is
  * not empty). */

 void output_function_value( void ) const;

 };  // end( class( InvestmentFunction ) )

/*--------------------------------------------------------------------------*/
/*---------------------- CLASS InvestmentFunctionState ---------------------*/
/*--------------------------------------------------------------------------*/
/// class to describe the "internal state" of an InvestmentFunction
/** Derived class from State to describe the "internal state" of an
 * InvestmentFunction, i.e., its global pool. This means saving the
 * linearization constants, the types of the linearizations, the associated
 * Solution, and the coefficients of the important combination of
 * linearizations. */

class InvestmentFunctionState : public State
{
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/

public:

/*-------------------------------- FRIENDS ---------------------------------*/

 friend InvestmentFunction;

/*---------- CONSTRUCTING AND DESTRUCTING InvestmentFunctionState ----------*/

 /// constructor, doing everything or nothing.
 /** Constructor of InvestmentFunctionState. If provided with a pointer to a
  * InvestmentFunction, it immediately copies its "internal state", which is
  * the only way in which the InvestmentFunctionState can be initialised out
  * of an existing InvestmentFunction. If nullptr is passed (as by default),
  * then an "empty" InvestmentFunctionState is constructed that can only be
  * filled by calling deserialize(). */

 InvestmentFunctionState( const InvestmentFunction * function = nullptr );

/*--------------------------------------------------------------------------*/
 /// de-serialize a InvestmentFunctionState out of netCDF::NcGroup
 /** De-serialize a InvestmentFunctionState out of netCDF::NcGroup; see
  * InvestmentFunctionState::serialize() for a description of the format.
  *
  * @param group The netCDF::NcGroup containing the
  *        InvestmentFunctionState. */

 void deserialize( const netCDF::NcGroup & group ) override;

/*--------------------------------------------------------------------------*/
 /// destructor

 virtual ~InvestmentFunctionState() {}

/*------ METHODS DESCRIBING THE BEHAVIOR OF A InvestmentFunctionState ------*/

 /// serialize a InvestmentFunctionState into a netCDF::NcGroup
 /** This method serializes this InvestmentFunctionState into the provided
  * netCDF::NcGroup, so that it can later be read back by deserialize(). After
  * the call, \p group will contain the attribute "type", common to all State,
  * and everything necessary to describe a GlobalPool (see
  * InvestmentFunction::GlobalPool::serialize()).
  *
  * @param group The netCDF::NcGroup into which into which this
  *        InvestmentFunctionState will be serialized. */

 void serialize( netCDF::NcGroup & group ) const override;

/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/

protected:

/*-------------------------- PROTECTED METHODS -----------------------------*/

 void print( std::ostream &output ) const override {
  output << "InvestmentFunctionState [" << this
         << "] with max global pool element " << global_pool.size();
  }

/*--------------------------- PROTECTED FIELDS -----------------------------*/
 /// global pool of linearizations

 InvestmentFunction::GlobalPool global_pool;

/*---------------------- PRIVATE PART OF THE CLASS -------------------------*/

private:

/*---------------------------- PRIVATE FIELDS ------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class( InvestmentFunctionState ) )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

/** @} end( group( InvestmentFun_CLASSES ) ) -------------------------------*/
/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

#endif  /* InvestmentFunction.h included */

/*--------------------------------------------------------------------------*/
/*------------------- End File InvestmentFunction.h ------------------------*/
/*--------------------------------------------------------------------------*/
