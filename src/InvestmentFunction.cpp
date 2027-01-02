/*--------------------------------------------------------------------------*/
/*---------------------- File InvestmentFunction.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the InvestmentFunction class.
 *
 * \author Rafael Durbano Lobato \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Rafael Durbano Lobato
 */
/*--------------------------------------------------------------------------*/
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "BlockSolverConfig.h"
#include "FRealObjective.h"
#include "Modification.h"
#include "Observer.h"
#include "OneVarConstraint.h"
#include "RBlockConfig.h"
#include "InvestmentFunction.h"
#include "LinearFunction.h"
#include "SMSTypedefs.h"

#include <algorithm>
#include <cmath>
#include <chrono>
#include <cstdint>
#include <functional>
#include <fstream>
#include <iostream>
#include <mutex>
#include <queue>
#include <unordered_map>
#include <unordered_set>

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*------------------------------ LOCAL HELPERS -----------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

/* Sets a flag for as long as it lives, and puts back the value it found on
 * every way out of the scope, a return or an exception alike. restore() puts
 * it back earlier, where the flag must be down before the scope ends; the
 * destructor then writes the same value again. */

class FlagGuard {
 public:
 FlagGuard( bool & flag , bool value ) : f_flag( flag ) , f_saved( flag ) {
  f_flag = value;
  }
 FlagGuard( const FlagGuard & ) = delete;
 FlagGuard & operator=( const FlagGuard & ) = delete;
 ~FlagGuard() { restore(); }
 void restore( void ) { f_flag = f_saved; }
 private:
 bool & f_flag;
 const bool f_saved;
};

constexpr double NaN = std::numeric_limits< double >::quiet_NaN();

// the lock of what the InvestmentFunction print and append to their files:
// with the components of an InvestmentBlock computed in parallel, each line
// and each record is written whole
std::mutex & output_mutex( void ) {
 static std::mutex m;
 return( m );
 }

// the value of the parameter with the given name in a list of pairs, nullptr
// if it is not there
template< class T >
const T * find_par( const std::vector< std::pair< std::string , T > > & pars ,
                    const std::string & name ) {
 for( const auto & [ n , v ] : pars )
  if( n == name )
   return( & v );
 return( nullptr );
 }

}  // namespace

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register InvestmentFunction to the Block factory

SMSpp_insert_in_factory_cpp_1( InvestmentFunction );
SMSpp_insert_in_factory_cpp_1( InvestmentFunctionState );

/*--------------------------------------------------------------------------*/
/*---------------------------------TODO-------------------------------------*/
/*--------------------------------------------------------------------------*/

void InvestmentFunction::load( std::istream &input , char frmt ) {
 throw( std::logic_error( "InvestmentFunction::load(): "
                          "not implemented yet." ) );
}

/*--------------------------------------------------------------------------*/
/*------------ CONSTRUCTING AND DESTRUCTING InvestmentFunction -------------*/
/*--------------------------------------------------------------------------*/

InvestmentFunction::InvestmentFunction
( Block * inner_block , VarVector && x , IndexVector && asset_indices ,
  AssetTypeVector && asset_type , RealVector && cost ,
  RealVector && disinvestment_cost , Observer * const observer )
 : C05Function( observer ) , f_blocks_are_updated( false ) ,
   f_solver_status( kUnEval ) , f_diagonal_linearization_required( false ) ,
   f_id( this ) {

 set_inner_block( inner_block );
 set_variables( std::move( x ) );

 v_asset_indices = std::move( asset_indices );
 v_asset_type = std::move( asset_type );
 v_cost = std::move( cost );
 v_disinvestment_cost = std::move( disinvestment_cost );
 set_pieces();   // the inner Block came before the assets

 f_violated_constraint = { Inf< Index >() , eLHS };

 v_events.resize( max_event_number() );

 // default parameter values

 f_compute_linearization = get_dflt_int_par( intComputeLinearization );
 AAccMlt = get_dflt_dbl_par( dblAAccMlt );
 set_par( intGPMaxSz , C05Function::get_dflt_int_par( intGPMaxSz ) );
}

/*--------------------------------------------------------------------------*/

InvestmentFunction::~InvestmentFunction() {
 // remove the Solver that this InvestmentFunction registered in the inner
 // Blocks, then delete them
 unconfigure_inner_Block_Solver();

 for( auto block : v_Block )
  delete block;
}

/*--------------------------------------------------------------------------*/

void InvestmentFunction::deserialize( const netCDF::NcGroup & group ,
                                      ModParam issueMod ) {

 // ReplicateBatteryUnits, ReplicateIntermittentUnits and AssetMethod are
 // refused, rather than read as a different model: each asset names the
 // methods that size it in "AssetSetter"

 for( const char * name : { "ReplicateBatteryUnits" ,
                            "ReplicateIntermittentUnits" } )
  if( ! group.getAtt( name ).isNull() )
   throw( std::logic_error( std::string( "InvestmentFunction::deserialize: "
                            "the attribute '" ) + name + "' is no longer "
                            "supported: say how each asset is sized with "
                            "'AssetSetter' and 'AssetLinearization'." ) );

 if( ! group.getVar( "AssetMethod" ).isNull() )
  throw( std::logic_error( "InvestmentFunction::deserialize: the variable "
                           "'AssetMethod' is no longer supported: say how "
                           "each asset is sized with 'AssetSetter' and "
                           "'AssetLinearization', as \"UCBlock::resize_unit\" "
                           "and \"UCBlock::get_resize_unit_linearization\" "
                           "for 1, \"UCBlock::replicate\" and "
                           "\"UCBlock::get_replicate_linearization\" for 0, "
                           "with 'AssetFeasibilityCut' 0." ) );

 // Deserialize the dimensions

 // Number of assets

 Index num_assets;

 if( ! deserialize_dim( group , "NumAssets" , num_assets ) )
  num_assets = 0;

 // Deserialize the asset -> active-variable mapping (optional; default
 // identity, i.e. asset i uses the i-th active variable). When set, asset i
 // uses active variable v_asset_var_index[ i ]; this lets several
 // InvestmentFunction share the same active variables while each invests only
 // in some of them (the multi-period case). Absent, it is the identity.
 deserialize_one_each( group , "AssetVarIndex" , num_assets ,
                       v_asset_var_index );

 if( ! v_x.empty() ) {
  if( ! v_asset_var_index.empty() )
   // mapping mode: one entry per asset, each pointing to an active variable
   check_indices( v_asset_var_index , v_x.size() , "InvestmentFunction::"
                  "deserialize: the 'AssetVarIndex' entry" );
  else if( num_assets != v_x.size() )
   // identity mode: one asset per active variable, same order
   throw( std::logic_error( "InvestmentFunction::deserialize: the number of "
                            "assets to invest (" +
                            std::to_string( num_assets ) + ") is different "
                            "from the number of active variables (" +
                            std::to_string( v_x.size() ) + ")." ) );
 }

 // Deserialize the per-asset variable baseline (optional; absent => the
 // baseline is the InstalledQuantity datum, as in the single-period case).
 // When present, entry i is the index of the active variable whose value is
 // asset i's baseline -- the multi-period transition: the component of period
 // t reads the design variable of period t-1 (see add_linear_term()).
 deserialize_one_each( group , "AssetBaselineVarIndex" , num_assets ,
                       v_asset_baseline_var_index );

 if( ! v_x.empty() )
  check_indices( v_asset_baseline_var_index , v_x.size() ,
                 "InvestmentFunction::deserialize: the "
                 "'AssetBaselineVarIndex' entry" );

 // Number of linear constraints

 Index num_constraints;

 if( ! deserialize_dim( group , "NumConstraints" , num_constraints ) )
  num_constraints = 0;

 // Deserialize the assets; names worked out for an inner Block read before
 // are not those of the instance [see set_asset_names()]

 if( f_derived_names ) {
  v_asset_setter_name.clear();
  v_asset_linearization_name.clear();
  }
 f_derived_names = false;

 if( num_assets ) {

  // Deserialize the asset indices.

  if( ! deserialize_one_each( group , "Assets" , num_assets ,
                              v_asset_indices ) )
   throw( std::logic_error( "InvestmentFunction::deserialize: the 'Assets' "
                            "netCDF variable must be provided." ) );

  // Deserialize the types of assets.

  if( ! deserialize_one_each( group , "AssetType" , num_assets ,
                              v_asset_type ) )
   v_asset_type.resize( num_assets , eUnitBlock );

  // The names of the methods that write each asset and read it back. They
  // go together; without them they are worked out of the class of each unit
  // [see resolve_asset_methods()].

  ::deserialize( group , "AssetSetter" , num_assets , v_asset_setter_name ,
                 true );
  ::deserialize( group , "AssetLinearization" , num_assets ,
                 v_asset_linearization_name , true );

  if( v_asset_setter_name.empty() != v_asset_linearization_name.empty() )
   throw( std::logic_error( "InvestmentFunction::deserialize: 'AssetSetter' "
                            "and 'AssetLinearization' go together, and only "
                            "one of them is there." ) );

  deserialize_one_each( group , "AssetFeasibilityCut" , num_assets ,
                        v_asset_feasibility_cut );
  for( const auto cut : v_asset_feasibility_cut )
   if( ( cut != 0 ) && ( cut != 1 ) )
    throw( std::logic_error( "InvestmentFunction::deserialize: invalid "
                             "AssetFeasibilityCut: " + std::to_string( cut ) +
                             "." ) );

  // the index and the type of each asset, packed in one number
  const auto key = [ & ]( Index j , unsigned int type ) {
   return( ( std::uint64_t( v_asset_indices[ j ] ) << 32 ) | type );
   };

  std::unordered_set< std::uint64_t > keys;
  for( Index j = 0 ; j < v_asset_indices.size() ; ++j )
   if( ! keys.insert( key( j , v_asset_type[ j ] ) ).second )
    throw( std::logic_error
           ( "InvestmentFunction::deserialize: asset with index " +
             std::to_string( v_asset_indices[ j ] ) + " and type " +
             std::to_string( v_asset_type[ j ] ) + " is duplicated." ) );

  // the second size of a unit goes with its first [see AssetType]
  for( Index j = 0 ; j < v_asset_indices.size() ; ++j )
   if( ( v_asset_type[ j ] == eSecondSize ) &&
       ( ! keys.count( key( j , eUnitBlock ) ) ) )
    throw( std::logic_error( "InvestmentFunction::deserialize: asset " +
                             std::to_string( j ) + " is the second size of "
                             "unit " + std::to_string( v_asset_indices[ j ] ) +
                             ", which has no asset of type 0." ) );

  // Deserialize the costs of investments; absent, all coefficients are zero

  if( ! deserialize_one_each( group , "Cost" , num_assets , v_cost ) )
   v_cost.resize( num_assets , 0 );

  // Deserialize the costs of disinvestments; absent, all of them are zero

  if( ! deserialize_one_each( group , "DisinvestmentCost" , num_assets ,
                              v_disinvestment_cost ) )
   v_disinvestment_cost.resize( num_assets , 0 );

  // Deserialize the limits on the change over the baseline; absent, + INF

  const auto limit = [ & ]( const std::string & name ) {
   RealVector v;
   deserialize_one_each( group , name , num_assets , v );
   for( auto l : v )
    if( ! ( l >= 0 ) )
     throw( std::invalid_argument( "InvestmentFunction::deserialize: the '" +
                                   name + "' netCDF variable of group '" +
                                   group.getName() + "' must be >= 0." ) );
   return( v );
   };
  set_variation_limits( limit( "MaxInvestment" ) ,
                        limit( "MaxDisinvestment" ) );


  // Deserialize the amount of assets currently installed in the system

  deserialize_one_each( group , "InstalledQuantity" , num_assets ,
                        v_installed_quantity );

  // A variable baseline excludes the InstalledQuantity datum: both answer
  // "how much was there before", having the two together is ambiguous.
  if( ( ! v_asset_baseline_var_index.empty() ) &&
      ( ! v_installed_quantity.empty() ) )
   throw( std::logic_error( "InvestmentFunction::deserialize: "
                            "'AssetBaselineVarIndex' cannot be combined with "
                            "'InstalledQuantity'." ) );

 } // end( if( num_assets ) )

 // Deserialize the linear constraints

 if( num_constraints ) {

  // absent, the lower bounds are - infinity and the upper ones infinity

  if( ! deserialize_one_each( group , "Constraints_LowerBound" ,
                              num_constraints , v_constraints_lower_bound ) )
   v_constraints_lower_bound.resize( num_constraints , -Inf< double >() );

  if( ! deserialize_one_each( group , "Constraints_UpperBound" ,
                              num_constraints , v_constraints_upper_bound ) )
   v_constraints_upper_bound.resize( num_constraints , Inf< double >() );

  for( Index i = 0 ; i < num_constraints ; ++i )
   if( v_constraints_lower_bound[ i ] > v_constraints_upper_bound[ i ] )
    throw( std::logic_error
           ( "InvestmentFunction::deserialize: Constraints_LowerBound[" +
             std::to_string( i ) + "] = " +
             std::to_string( v_constraints_lower_bound[ i ] ) + " > " +
             std::to_string( v_constraints_upper_bound[ i ] ) + " = " +
             "Constraints_UpperBound[" + std::to_string( i ) + "]." ) );

  auto A = group.getVar( "Constraints_A" );
  if( A.isNull() )
   throw( std::logic_error( "InvestmentFunction::deserialize: the netCDF "
                            "variable 'Constraints_A' has not been "
                            "provided." ) );

  auto dim_A = A.getDims();
  if( ( A.getDimCount() != 2 ) ||
      ( dim_A[ 0 ].getSize() != num_constraints ) ||
      ( dim_A[ 1 ].getSize() != num_assets ) )
   throw( std::logic_error( "InvestmentFunction::deserialize: the netCDF "
                            "variable 'Constraints_A' must have dimensions "
                            "'NumConstraints' x 'NumAssets'" ) );

  v_A.resize( num_constraints );
  for( Index i = 0 ; i < v_A.size() ; ++i ) {
   v_A[ i ].resize( num_assets );
   A.getVar( { i , 0 } , { 1 , num_assets } , v_A[ i ].data() );
  }

 } // end( deserialize linear constraints )

 // Deserialize the inner Block(s)

 auto inner_block_group = group.getGroup( BLOCK_NAME );
 if( inner_block_group.isNull() )
  throw( std::logic_error( "InvestmentFunction::deserialize: the '" +
                           BLOCK_NAME + "' group must be present." ) );

 if( f_external_inner_block ) {

  // The inner Block is provided from outside (a piece of a split inner
  // Block, see deserialize( group , inner , issueMod )): the "InnerBlock"
  // sub-group, which describes the whole inner Block, is NOT read.

  set_inner_block( f_external_inner_block );
  }
 else {
  auto inner_block = Block::new_Block( inner_block_group , this );

  if( ! inner_block )
   throw( std::logic_error( "InvestmentFunction::deserialize: it was not "
                            "possible to create the inner Block from group '" +
                            BLOCK_NAME + "'." ) );

  set_inner_block( inner_block );
  }

 // the methods of the assets are resolved now that the pieces of the inner
 // Block are known [see set_pieces()], so that an inner Block they cannot be
 // called on is refused here and not at the first compute(): the one read
 // here is then deleted, and the one given from outside handed back to its
 // owner, as when Block::deserialize() refuses the group (a weight that is
 // not positive)
 try {
  if( ! v_pieces.empty() )
   resolve_asset_methods();
  Block::deserialize( group );
  }
 catch( ... ) {
  set_inner_block( nullptr , ! f_external_inner_block );
  throw;
  }

}  // end( InvestmentFunction::deserialize )

/*--------------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/

void InvestmentFunction::set_default_inner_Block_BlockConfig() {
 for( auto inner_block : v_Block ) {
  if( ! inner_block )
   continue;
  auto config = new OCRBlockConfig( inner_block );
  config->clear();
  config->apply( inner_block );
  delete config;
  }
}

/*--------------------------------------------------------------------------*/

void InvestmentFunction::set_default_inner_Block_BlockSolverConfig() {
 unconfigure_inner_Block_Solver();
}

/*--------------------------------------------------------------------------*/

void InvestmentFunction::set_unit_BlockConfig( BlockConfig * bc ) {
 for( Index i = 0 ; i < get_number_investment_sub_blocks() ; ++i ) {
  const auto piece = get_piece( i );
  if( ! piece ) {
   if( ! bc )
    continue;
   throw( std::logic_error( "InvestmentFunction::set_unit_BlockConfig: "
                            "the inner Block has no piece " +
                            std::to_string( i ) ) );
   }

  if( bc )
   bc->apply( piece );
  else {
   // the default configuration, as set_default_inner_Block_BlockConfig()
   // does for the whole inner Block
   BlockConfig reset( false );
   reset.apply( piece );
   }
  }
}

/*--------------------------------------------------------------------------*/

void InvestmentFunction::unconfigure_inner_Block_Solver() {
 for( Index i = 0 ; i < v_BSC.size() ; ++i ) {
  if( v_BSC[ i ] && ( i < v_Block.size() ) && v_Block[ i ] )
   v_BSC[ i ]->apply( v_Block[ i ] );
  delete v_BSC[ i ];
  }

 v_BSC.clear();

 // a Solver registered later is a new one, even if it has the address of
 // one deleted here [see push_parameters()]
 f_last_solver = nullptr;
}

/*--------------------------------------------------------------------------*/

void InvestmentFunction::set_ComputeConfig( const ComputeConfig * scfg )
{
 if( v_Block.empty() ||
     std::any_of( v_Block.cbegin() , v_Block.cend() ,
                  []( Block * b ) { return( b == nullptr ); } ) )
  throw( std::logic_error( "InvestmentFunction::set_ComputeConfig: "
                           "the inner Block is not present" ) );

 // the inner Block, its Solver and the parameters of the latter may all
 // change here
 f_solver_changed = true;

 if( ( ! scfg ) || ( ! scfg->f_extra_Configuration ) ) {
  if( ( ! scfg ) || ( ! scfg->diff() ) )
   set_default_inner_Block_configuration();
  }
 else {
  auto config_map = dynamic_cast
   < SimpleConfiguration< std::map< std::string , Configuration * > > * >
   ( scfg->f_extra_Configuration );

  if( ! config_map )
   // An invalid extra Configuration has been provided
   throw( std::invalid_argument( "InvestmentFunction::set_ComputeConfig: "
                                 "invalid extra_Configuration" ) );

  for( const auto & [ key , config ] : config_map->f_value ) {
   if( key == "BlockConfig" ) {
    if( ! config ) {
     if( ! scfg->diff() )
      // A BlockConfig for the inner Block was not provided. The inner Block
      // is configured to its default configuration.
      set_default_inner_Block_BlockConfig();
     }
    else if( auto block_config = dynamic_cast< BlockConfig * >( config ) ) {
     // A BlockConfig for the inner Block has been provided. Apply it to
     // every (replica) inner Block.
     for( auto inner_block : v_Block )
      block_config->apply( inner_block );
     }
    else
     // An invalid Configuration has been provided.
     throw( std::invalid_argument(
             "InvestmentFunction::set_ComputeConfig: the Configuration "
             "associated with key \"BlockConfig\" is not a BlockConfig" ) );
    }
   else
    if( key == "BlockSolverConfig" ) {
     if( ! config ) {
      if( ! scfg->diff() )
       // A BlockSolverConfig for the inner Block was not provided. The
       // Solver that this InvestmentFunction has registered in the inner
       // Block (and in its sub-Block) are unregistered and deleted
       set_default_inner_Block_BlockSolverConfig();
      }
     else
      if( auto bsc = dynamic_cast< BlockSolverConfig * >( config ) ) {
       // A BlockSolverConfig for the inner Block has been provided. Apply
       // it to every (replica) inner Block through a private clone per
       // Block, which then remains, clear()-ed, as the cleanup object of
       // that Block: having done the apply() itself, it records the Solver
       // registered there and its cleared apply() removes exactly them
       // [see BlockSolverConfig::apply()]
       unconfigure_inner_Block_Solver();   // clean up for the new arrival
       v_BSC.reserve( v_Block.size() );
       for( auto inner_block : v_Block ) {
        auto cBSC = bsc->clone();
        cBSC->apply( inner_block );
        cBSC->clear();
        v_BSC.push_back( cBSC );
        }
       }
      else
       // An invalid Configuration has been provided.
       throw( std::invalid_argument(
               "InvestmentFunction::set_ComputeConfig: the Configuration "
               "associated with key \"BlockSolverConfig\" is not a "
               "BlockSolverConfig" ) );
     }
    else
     if( key == "UnitBlockConfig" ) {
      if( ! config ) {
       if( ! scfg->diff() )
        set_unit_BlockConfig( nullptr );
       }
      else
       if( auto bc = dynamic_cast< BlockConfig * >( config ) )
        set_unit_BlockConfig( bc );
       else
        throw( std::invalid_argument(
                "InvestmentFunction::set_ComputeConfig: the Configuration "
                "associated with key \"UnitBlockConfig\" is not a "
                "BlockConfig" ) );
      }
     else
      // An invalid key has been provided.
      throw( std::invalid_argument( "InvestmentFunction::set_ComputeConfig: "
                                    "invalid key: " + key ) );
   }
  }

 // finally, the parameters of the InvestmentFunction itself, as in
 // LagBFunction: last, since some of them are kept for the Solver of the
 // inner Block, whose names need it. A reset forgets those kept, leaving
 // the Solver with the ones of its BlockSolverConfig, and sets the others
 // to their default [see f_reset]; the parameters of scfg are then set one
 // by one, by name, as ThinComputeInterface::set_ComputeConfig() does
 if( ( ! scfg ) || ( ! scfg->diff() ) ) {
  f_CC.clear();
  f_CC.set_diff( true );
  f_CC_changed = false;
  FlagGuard reset( f_reset , true );
  ThinComputeInterface::set_ComputeConfig();
  }

 if( ! scfg )
  return;

 const auto check = [ scfg ]( bool set , const std::string & type ,
                              const std::string & name ) {
  if( ( ! set ) && ( ! scfg->relax() ) )
   throw( std::invalid_argument( "InvestmentFunction::set_ComputeConfig: "
                                 "invalid " + type + " parameter name " +
                                 name ) );
  };

 for( const auto & [ name , value ] : scfg->int_pars )
  check( set_par( name , value ) , "int" , name );
 for( const auto & [ name , value ] : scfg->dbl_pars )
  check( set_par( name , value ) , "double" , name );
 for( const auto & [ name , value ] : scfg->str_pars )
  check( set_par( name , value ) , "string" , name );
 for( const auto & [ name , value ] : scfg->vint_pars )
  check( set_par( name , value ) , "vector-of-int" , name );
 for( const auto & [ name , value ] : scfg->vdbl_pars )
  check( set_par( name , value ) , "vector-of-double" , name );
 for( const auto & [ name , value ] : scfg->vstr_pars )
  check( set_par( name , value ) , "vector-of-string" , name );

 }  // end( InvestmentFunction::set_ComputeConfig )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::set_variables( VarVector && x )
{
 // The cost vectors are indexed by asset, so their size is the number of
 // assets, which need not equal the number of active variables (the latter is
 // larger when several components share the same variables; see
 // set_asset_variable_indices()).
 if( ! v_cost.empty() )
  if( v_cost.size() != v_asset_indices.size() )
   throw( std::logic_error("InvestmentFunction::set_variables: the number of "
                           "linear coefficients is " +
                           std::to_string( v_cost.size() ) +
                           ", but there are " +
                           std::to_string( v_asset_indices.size() ) +
                           " assets" ) );

 if( ! v_disinvestment_cost.empty() )
  if( v_disinvestment_cost.size() != v_asset_indices.size() )
   throw( std::logic_error("InvestmentFunction::set_variables: the number of "
                           "disinvestment coefficients is " +
                           std::to_string( v_disinvestment_cost.size() ) +
                           ", but there are " +
                           std::to_string( v_asset_indices.size() ) +
                           " assets" ) );

 v_x = std::move( x );
 f_blocks_are_updated = false;
}  // end( InvestmentFunction::set_variables )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::set_par( const idx_type par , const int value ) {
 switch( par ) {

  case( intComputeLinearization ):
   f_compute_linearization = value;
   return;

  case( intGPMaxSz ): {
   if( value < 0 )
    throw( std::invalid_argument( "InvestmentFunction::set_par: intGPMaxSz "
                                  "must be non-negative" ) );

   auto old_size = global_pool.size();

   global_pool.resize( value );

   if( f_Observer && ( decltype( old_size )( value ) < old_size ) ) {
    // The size of the global pool is being reduced. We store in "which" the
    // indices of the deleted linearizations.
    Subset which( old_size - value );
    std::iota( which.begin() , which.end() , value );
    f_Observer->add_Modification
     ( std::make_shared< C05FunctionMod >
       ( this , C05FunctionMod::GlobalPoolRemoved , std::move( which ) , 0 ) );
   }

   return;
  }

  case( intLPMaxSz ):
   if( value < 1 )
    throw( std::invalid_argument( "InvestmentFunction::set_par: intLPMaxSz "
                                  "must be positive" ) );
 }

 // a parameter of the Solver of the inner Block, which a reset leaves to
 // its BlockSolverConfig [see set_ComputeConfig()]
 if( const auto ipar = inner_int_par( par ) ; ipar < Inf< idx_type >() ) {
  if( ! f_reset )
   add_par( inner_int_name( par , ipar ) , value );
  return;
  }

 C05Function::set_par( par , value );

}  // end( InvestmentFunction::set_par( int ) )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::set_par( const idx_type par , const double value ) {
 switch( par ) {
  case( dblAAccMlt ):
   AAccMlt = value;
   return;
  // given to the Solver in its units by compute(), none before they are
  // set, and a reset leaves the Solver with its own [see f_abs_acc]
  case( dblAbsAcc ):
   f_abs_acc = f_reset ? NaN : value;
   return;
  case( dblUpCutOff ):
   f_up_cut = f_reset ? NaN : std::isnan( value ) ? Inf< double >() : value;
   return;
  case( dblLwCutOff ):
   f_lw_cut = f_reset ? NaN : std::isnan( value ) ? - Inf< double >() : value;
   return;
  }

 if( const auto ipar = inner_dbl_par( par ) ; ipar < Inf< idx_type >() ) {
  if( ! f_reset )
   add_par( inner_dbl_name( par , ipar ) , value );
  return;
  }

 C05Function::set_par( par , value );

}  // end( InvestmentFunction::set_par( double ) )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::set_par( const idx_type par , std::string && value )
{
 if( par == strOutputFilename ) {
  f_output_filename = std::move( value );
  return;
  }

 if( const auto ipar = inner_str_par( par ) ; ipar < Inf< idx_type >() ) {
  if( ! f_reset )
   add_par( inner_par_name( ipar , 's' ) , std::move( value ) );
  return;
  }

 C05Function::set_par( par , std::move( value ) );

}  // end( InvestmentFunction::set_par( string ) )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::set_par( const idx_type par ,
                                  std::vector< int > && value ) {
 if( const auto ipar = inner_vint_par( par ) ; ipar < Inf< idx_type >() ) {
  if( ! f_reset )
   add_par( inner_par_name( ipar , 'I' ) , std::move( value ) );
  return;
  }

 C05Function::set_par( par , std::move( value ) );
}

/*--------------------------------------------------------------------------*/

void InvestmentFunction::set_par( const idx_type par ,
                                  std::vector< double > && value ) {
 if( const auto ipar = inner_vdbl_par( par ) ; ipar < Inf< idx_type >() ) {
  if( ! f_reset )
   add_par( inner_par_name( ipar , 'D' ) , std::move( value ) );
  return;
  }

 C05Function::set_par( par , std::move( value ) );
}

/*--------------------------------------------------------------------------*/

void InvestmentFunction::set_par( const idx_type par ,
                                  std::vector< std::string > && value ) {
 if( const auto ipar = inner_vstr_par( par ) ; ipar < Inf< idx_type >() ) {
  if( ! f_reset )
   add_par( inner_par_name( ipar , 'S' ) , std::move( value ) );
  return;
  }

 C05Function::set_par( par , std::move( value ) );
}

/*--------------------------------------------------------------------------*/
/*------------------- METHODS FOR HANDLING THE PARAMETERS ------------------*/
/*--------------------------------------------------------------------------*/

ThinComputeInterface::idx_type
InvestmentFunction::inner_int_par( idx_type par ) {
 if( par < intLastAlgParTCI )
  return( par );
 if( par == intLPMaxSz )
  return( CDASolver::intMaxDSol );
 if( ( par >= intLastParInvestmentF ) && ( par < Inf< idx_type >() ) )
  return( par - intLastParInvestmentF + Solver::intLastAlgPar );
 return( Inf< idx_type >() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

ThinComputeInterface::idx_type
InvestmentFunction::inner_dbl_par( idx_type par ) {
 if( par < dblLastAlgParTCI )
  return( par );
 switch( par ) {
  case( dblRelAcc ):  return( Solver::dblRelAcc );
  case( dblRAccLin ): return( CDASolver::dblRAccDSol );
  case( dblAAccLin ): return( CDASolver::dblAAccDSol );
  }
 if( ( par >= dblLastParInvestmentF ) && ( par < Inf< idx_type >() ) )
  return( par - dblLastParInvestmentF + Solver::dblLastAlgPar );
 return( Inf< idx_type >() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

ThinComputeInterface::idx_type
InvestmentFunction::inner_str_par( idx_type par ) {
 if( ( par >= strLastParInvestmentF ) && ( par < Inf< idx_type >() ) )
  return( par - strLastParInvestmentF + Solver::strLastAlgPar );
 return( Inf< idx_type >() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

ThinComputeInterface::idx_type
InvestmentFunction::inner_vint_par( idx_type par ) {
 if( ( par >= vintLastParC05F ) && ( par < Inf< idx_type >() ) )
  return( par - vintLastParC05F + Solver::vintLastAlgPar );
 return( Inf< idx_type >() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

ThinComputeInterface::idx_type
InvestmentFunction::inner_vdbl_par( idx_type par ) {
 if( ( par >= vdblLastParC05F ) && ( par < Inf< idx_type >() ) )
  return( par - vdblLastParC05F + Solver::vdblLastAlgPar );
 return( Inf< idx_type >() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

ThinComputeInterface::idx_type
InvestmentFunction::inner_vstr_par( idx_type par ) {
 if( ( par >= vstrLastParC05F ) && ( par < Inf< idx_type >() ) )
  return( par - vstrLastParC05F + Solver::vstrLastAlgPar );
 return( Inf< idx_type >() );
 }

/*--------------------------------------------------------------------------*/

std::string InvestmentFunction::inner_int_name( idx_type par ,
                                                idx_type ipar ) const {
 if( par < intLastAlgParTCI )
  return( C05Function::int_par_idx2str( par ) );
 if( par == intLPMaxSz )
  return( "intMaxDSol" );
 return( inner_par_name( ipar , 'i' ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

std::string InvestmentFunction::inner_dbl_name( idx_type par ,
                                                idx_type ipar ) const {
 if( par < dblLastAlgParTCI )
  return( C05Function::dbl_par_idx2str( par ) );
 switch( par ) {
  case( dblRelAcc ):  return( "dblRelAcc" );
  case( dblRAccLin ): return( "dblRAccDSol" );
  case( dblAAccLin ): return( "dblAAccDSol" );
  }
 return( inner_par_name( ipar , 'd' ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

std::string InvestmentFunction::inner_par_name( idx_type ipar ,
                                                char type ) const {
 const auto solver = get_inner_solver();
 if( ! solver )
  throw( std::invalid_argument( "InvestmentFunction::set_par: the "
                                "parameter is one of the Solver of the "
                                "inner Block, which has none" ) );
 switch( type ) {
  case( 'i' ): return( solver->int_par_idx2str( ipar ) );
  case( 'd' ): return( solver->dbl_par_idx2str( ipar ) );
  case( 's' ): return( solver->str_par_idx2str( ipar ) );
  case( 'I' ): return( solver->vint_par_idx2str( ipar ) );
  case( 'D' ): return( solver->vdbl_par_idx2str( ipar ) );
  }
 return( solver->vstr_par_idx2str( ipar ) );
 }

/*--------------------------------------------------------------------------*/

ThinComputeInterface::idx_type
InvestmentFunction::get_num_int_par( void ) const {
 const auto solver = get_inner_solver();
 if( solver && ( solver->get_num_int_par() > Solver::intLastAlgPar ) )
  return( solver->get_num_int_par() - Solver::intLastAlgPar +
          intLastParInvestmentF );
 return( intLastParInvestmentF );
 }

ThinComputeInterface::idx_type
InvestmentFunction::get_num_dbl_par( void ) const {
 const auto solver = get_inner_solver();
 if( solver && ( solver->get_num_dbl_par() > Solver::dblLastAlgPar ) )
  return( solver->get_num_dbl_par() - Solver::dblLastAlgPar +
          dblLastParInvestmentF );
 return( dblLastParInvestmentF );
 }

ThinComputeInterface::idx_type
InvestmentFunction::get_num_str_par( void ) const {
 const auto solver = get_inner_solver();
 if( solver && ( solver->get_num_str_par() > Solver::strLastAlgPar ) )
  return( solver->get_num_str_par() - Solver::strLastAlgPar +
          strLastParInvestmentF );
 return( strLastParInvestmentF );
 }

ThinComputeInterface::idx_type
InvestmentFunction::get_num_vint_par( void ) const {
 const auto solver = get_inner_solver();
 if( solver && ( solver->get_num_vint_par() > Solver::vintLastAlgPar ) )
  return( solver->get_num_vint_par() - Solver::vintLastAlgPar +
          vintLastParC05F );
 return( vintLastParC05F );
 }

ThinComputeInterface::idx_type
InvestmentFunction::get_num_vdbl_par( void ) const {
 const auto solver = get_inner_solver();
 if( solver && ( solver->get_num_vdbl_par() > Solver::vdblLastAlgPar ) )
  return( solver->get_num_vdbl_par() - Solver::vdblLastAlgPar +
          vdblLastParC05F );
 return( vdblLastParC05F );
 }

ThinComputeInterface::idx_type
InvestmentFunction::get_num_vstr_par( void ) const {
 const auto solver = get_inner_solver();
 if( solver && ( solver->get_num_vstr_par() > Solver::vstrLastAlgPar ) )
  return( solver->get_num_vstr_par() - Solver::vstrLastAlgPar +
          vstrLastParC05F );
 return( vstrLastParC05F );
 }

/*--------------------------------------------------------------------------*/
/* A parameter of the Solver of the inner Block is the value it has been
 * given, kept in f_CC, or else that of the Solver, or else the default;
 * the name of one of the :Solver itself is known only with the Solver. */

int InvestmentFunction::get_int_par( idx_type par ) const {
 switch( par ) {
  case( intGPMaxSz ):              return( global_pool.size() );
  case( intComputeLinearization ): return( f_compute_linearization );
  }

 if( const auto ipar = inner_int_par( par ) ; ipar < Inf< idx_type >() ) {
  const auto solver = get_inner_solver();
  if( ( ! solver ) && ( par >= intLastParInvestmentF ) )
   return( get_dflt_int_par( par ) );
  if( const auto v = find_par( f_CC.int_pars , inner_int_name( par , ipar ) ) )
   return( *v );
  return( solver ? solver->get_int_par( ipar ) : get_dflt_int_par( par ) );
  }

 return( C05Function::get_int_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

double InvestmentFunction::get_dbl_par( idx_type par ) const {
 switch( par ) {
  case( dblAAccMlt ):
   return( AAccMlt );
  case( dblAbsAcc ):
   return( std::isnan( f_abs_acc ) ? get_dflt_dbl_par( par ) : f_abs_acc );
  case( dblUpCutOff ):
   return( std::isnan( f_up_cut ) ? get_dflt_dbl_par( par ) : f_up_cut );
  case( dblLwCutOff ):
   return( std::isnan( f_lw_cut ) ? get_dflt_dbl_par( par ) : f_lw_cut );
  }

 if( const auto ipar = inner_dbl_par( par ) ; ipar < Inf< idx_type >() ) {
  const auto solver = get_inner_solver();
  if( ( ! solver ) && ( par >= dblLastParInvestmentF ) )
   return( get_dflt_dbl_par( par ) );
  if( const auto v = find_par( f_CC.dbl_pars , inner_dbl_name( par , ipar ) ) )
   return( *v );
  return( solver ? solver->get_dbl_par( ipar ) : get_dflt_dbl_par( par ) );
  }

 return( C05Function::get_dbl_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

const std::string & InvestmentFunction::get_str_par( idx_type par ) const {
 if( par == strOutputFilename )
  return( f_output_filename );

 if( const auto ipar = inner_str_par( par ) ; ipar < Inf< idx_type >() ) {
  const auto solver = get_inner_solver();
  if( ! solver )
   return( get_dflt_str_par( par ) );
  if( const auto v = find_par( f_CC.str_pars , inner_par_name( ipar , 's' ) ) )
   return( *v );
  return( solver->get_str_par( ipar ) );
  }

 return( C05Function::get_str_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

const std::vector< int > & InvestmentFunction::get_vint_par( idx_type par )
 const {
 if( const auto ipar = inner_vint_par( par ) ; ipar < Inf< idx_type >() ) {
  const auto solver = get_inner_solver();
  if( ! solver )
   return( get_dflt_vint_par( par ) );
  if( const auto v = find_par( f_CC.vint_pars ,
                               inner_par_name( ipar , 'I' ) ) )
   return( *v );
  return( solver->get_vint_par( ipar ) );
  }

 return( C05Function::get_vint_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

const std::vector< double > & InvestmentFunction::get_vdbl_par(
                                                  idx_type par ) const {
 if( const auto ipar = inner_vdbl_par( par ) ; ipar < Inf< idx_type >() ) {
  const auto solver = get_inner_solver();
  if( ! solver )
   return( get_dflt_vdbl_par( par ) );
  if( const auto v = find_par( f_CC.vdbl_pars ,
                               inner_par_name( ipar , 'D' ) ) )
   return( *v );
  return( solver->get_vdbl_par( ipar ) );
  }

 return( C05Function::get_vdbl_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

const std::vector< std::string > & InvestmentFunction::get_vstr_par(
                                                  idx_type par ) const {
 if( const auto ipar = inner_vstr_par( par ) ; ipar < Inf< idx_type >() ) {
  const auto solver = get_inner_solver();
  if( ! solver )
   return( get_dflt_vstr_par( par ) );
  if( const auto v = find_par( f_CC.vstr_pars ,
                               inner_par_name( ipar , 'S' ) ) )
   return( *v );
  return( solver->get_vstr_par( ipar ) );
  }

 return( C05Function::get_vstr_par( par ) );
 }

/*--------------------------------------------------------------------------*/
/* The default of a parameter of the Solver of the inner Block is that of
 * the Solver, if there is one: the one it has before being given anything,
 * by its BlockSolverConfig or by this InvestmentFunction. */

int InvestmentFunction::get_dflt_int_par( idx_type par ) const {
 if( par == intComputeLinearization )
  return( 1 );
 if( const auto ipar = inner_int_par( par ) ; ipar < Inf< idx_type >() )
  if( const auto solver = get_inner_solver() )
   return( solver->get_dflt_int_par( ipar ) );
 return( C05Function::get_dflt_int_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

double InvestmentFunction::get_dflt_dbl_par( idx_type par ) const {
 if( const auto ipar = inner_dbl_par( par ) ; ipar < Inf< idx_type >() )
  if( const auto solver = get_inner_solver() )
   return( solver->get_dflt_dbl_par( ipar ) );
 return( C05Function::get_dflt_dbl_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

const std::string & InvestmentFunction::get_dflt_str_par( idx_type par )
 const {
 static const std::string empty;
 if( par == strOutputFilename )
  return( empty );
 if( const auto ipar = inner_str_par( par ) ; ipar < Inf< idx_type >() )
  if( const auto solver = get_inner_solver() )
   return( solver->get_dflt_str_par( ipar ) );
 return( C05Function::get_dflt_str_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

const std::vector< int > & InvestmentFunction::get_dflt_vint_par(
                                                  idx_type par ) const {
 if( const auto ipar = inner_vint_par( par ) ; ipar < Inf< idx_type >() )
  if( const auto solver = get_inner_solver() )
   return( solver->get_dflt_vint_par( ipar ) );
 return( C05Function::get_dflt_vint_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

const std::vector< double > & InvestmentFunction::get_dflt_vdbl_par(
                                                  idx_type par ) const {
 if( const auto ipar = inner_vdbl_par( par ) ; ipar < Inf< idx_type >() )
  if( const auto solver = get_inner_solver() )
   return( solver->get_dflt_vdbl_par( ipar ) );
 return( C05Function::get_dflt_vdbl_par( par ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

const std::vector< std::string > & InvestmentFunction::get_dflt_vstr_par(
                                                  idx_type par ) const {
 if( const auto ipar = inner_vstr_par( par ) ; ipar < Inf< idx_type >() )
  if( const auto solver = get_inner_solver() )
   return( solver->get_dflt_vstr_par( ipar ) );
 return( C05Function::get_dflt_vstr_par( par ) );
 }

/*--------------------------------------------------------------------------*/
/* A name that is neither one of the InvestmentFunction nor one of
 * C05Function (those of ThinComputeInterface included) is looked for among
 * those that the :Solver of the inner Block adds to the ones of Solver,
 * whose index is translated [see set_par()]. */

ThinComputeInterface::idx_type InvestmentFunction::int_par_str2idx(
                                        const std::string & name ) const {
 if( name == "intComputeLinearization" )
  return( intComputeLinearization );
 if( const auto par = C05Function::int_par_str2idx( name ) ;
     par < Inf< idx_type >() )
  return( par );
 if( const auto solver = get_inner_solver() )
  if( const auto ipar = solver->int_par_str2idx( name ) ;
      ( ipar >= Solver::intLastAlgPar ) && ( ipar < Inf< idx_type >() ) )
   return( ipar - Solver::intLastAlgPar + intLastParInvestmentF );
 return( Inf< idx_type >() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

ThinComputeInterface::idx_type InvestmentFunction::dbl_par_str2idx(
                                        const std::string & name ) const {
 if( const auto par = C05Function::dbl_par_str2idx( name ) ;
     par < Inf< idx_type >() )
  return( par );
 if( const auto solver = get_inner_solver() )
  if( const auto ipar = solver->dbl_par_str2idx( name ) ;
      ( ipar >= Solver::dblLastAlgPar ) && ( ipar < Inf< idx_type >() ) )
   return( ipar - Solver::dblLastAlgPar + dblLastParInvestmentF );
 return( Inf< idx_type >() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

ThinComputeInterface::idx_type InvestmentFunction::str_par_str2idx(
                                        const std::string & name ) const {
 if( name == "strOutputFilename" )
  return( strOutputFilename );
 if( const auto par = C05Function::str_par_str2idx( name ) ;
     par < Inf< idx_type >() )
  return( par );
 if( const auto solver = get_inner_solver() )
  if( const auto ipar = solver->str_par_str2idx( name ) ;
      ( ipar >= Solver::strLastAlgPar ) && ( ipar < Inf< idx_type >() ) )
   return( ipar - Solver::strLastAlgPar + strLastParInvestmentF );
 return( Inf< idx_type >() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

ThinComputeInterface::idx_type InvestmentFunction::vint_par_str2idx(
                                        const std::string & name ) const {
 if( const auto par = C05Function::vint_par_str2idx( name ) ;
     par < Inf< idx_type >() )
  return( par );
 if( const auto solver = get_inner_solver() )
  if( const auto ipar = solver->vint_par_str2idx( name ) ;
      ( ipar >= Solver::vintLastAlgPar ) && ( ipar < Inf< idx_type >() ) )
   return( ipar - Solver::vintLastAlgPar + vintLastParC05F );
 return( Inf< idx_type >() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

ThinComputeInterface::idx_type InvestmentFunction::vdbl_par_str2idx(
                                        const std::string & name ) const {
 if( const auto par = C05Function::vdbl_par_str2idx( name ) ;
     par < Inf< idx_type >() )
  return( par );
 if( const auto solver = get_inner_solver() )
  if( const auto ipar = solver->vdbl_par_str2idx( name ) ;
      ( ipar >= Solver::vdblLastAlgPar ) && ( ipar < Inf< idx_type >() ) )
   return( ipar - Solver::vdblLastAlgPar + vdblLastParC05F );
 return( Inf< idx_type >() );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

ThinComputeInterface::idx_type InvestmentFunction::vstr_par_str2idx(
                                        const std::string & name ) const {
 if( const auto par = C05Function::vstr_par_str2idx( name ) ;
     par < Inf< idx_type >() )
  return( par );
 if( const auto solver = get_inner_solver() )
  if( const auto ipar = solver->vstr_par_str2idx( name ) ;
      ( ipar >= Solver::vstrLastAlgPar ) && ( ipar < Inf< idx_type >() ) )
   return( ipar - Solver::vstrLastAlgPar + vstrLastParC05F );
 return( Inf< idx_type >() );
 }

/*--------------------------------------------------------------------------*/

const std::string & InvestmentFunction::int_par_idx2str( idx_type idx )
 const {
 static const std::string compute_linearization = "intComputeLinearization";
 if( idx == intComputeLinearization )
  return( compute_linearization );
 if( idx >= intLastParInvestmentF )
  if( const auto solver = get_inner_solver() )
   return( solver->int_par_idx2str( inner_int_par( idx ) ) );
 return( C05Function::int_par_idx2str( idx ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

const std::string & InvestmentFunction::dbl_par_idx2str( idx_type idx )
 const {
 if( idx >= dblLastParInvestmentF )
  if( const auto solver = get_inner_solver() )
   return( solver->dbl_par_idx2str( inner_dbl_par( idx ) ) );
 return( C05Function::dbl_par_idx2str( idx ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

const std::string & InvestmentFunction::str_par_idx2str( idx_type idx )
 const {
 static const std::string output_filename = "strOutputFilename";
 if( idx == strOutputFilename )
  return( output_filename );
 if( idx >= strLastParInvestmentF )
  if( const auto solver = get_inner_solver() )
   return( solver->str_par_idx2str( inner_str_par( idx ) ) );
 return( C05Function::str_par_idx2str( idx ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

const std::string & InvestmentFunction::vint_par_idx2str( idx_type idx )
 const {
 if( idx >= vintLastParC05F )
  if( const auto solver = get_inner_solver() )
   return( solver->vint_par_idx2str( inner_vint_par( idx ) ) );
 return( C05Function::vint_par_idx2str( idx ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

const std::string & InvestmentFunction::vdbl_par_idx2str( idx_type idx )
 const {
 if( idx >= vdblLastParC05F )
  if( const auto solver = get_inner_solver() )
   return( solver->vdbl_par_idx2str( inner_vdbl_par( idx ) ) );
 return( C05Function::vdbl_par_idx2str( idx ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

const std::string & InvestmentFunction::vstr_par_idx2str( idx_type idx )
 const {
 if( idx >= vstrLastParC05F )
  if( const auto solver = get_inner_solver() )
   return( solver->vstr_par_idx2str( inner_vstr_par( idx ) ) );
 return( C05Function::vstr_par_idx2str( idx ) );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- METHODS FOR EVENTS HANDLING -----------------------*/
/*--------------------------------------------------------------------------*/

void InvestmentFunction::reset_event_handler( int type , EventID id ) {
 if( ( type != eBeforeTermination ) && ( type != eAtTheBeginning ) )
  throw( std::invalid_argument( "InvestmentFunction: unsupported event "
                                "type " + std::to_string( type ) ) );

 if( id >= v_events[ type ].size() )
  throw( std::invalid_argument( "InvestmentFunction: incorrect event id " +
                                std::to_string( id ) + " for type " +
                                std::to_string( type ) ) );

 // a pointer to function, which target() finds in an EventHandler, while any
 // other handler gives it nullptr
 static int ( * const do_nothing )( void ) = []() -> int {
  return( ThinComputeInterface::eContinue ); };

 if( id == v_events[ type ].size() - 1 ) {
  // if the event is the last of its type, shorten the vector; moreover, if
  // any of the previous events is a do_nothing, keep shortening
  do
   v_events[ type ].pop_back();
  while( ( ! v_events[ type ].empty() ) &&
         [ & ]() {
          const auto f = v_events[ type ].back().target< int( * )( void ) >();
          return( f && ( *f == do_nothing ) ); }() );
 }
 else
  // the event is not the last of its type: replace it with a do_nothing to
  // avoid messing up with the id-s, which are positions in the vector
  v_events[ type ][ id ] = do_nothing;
}

/*--------------------------------------------------------------------------*/
/*-------- METHODS FOR HANDLING THE State OF THE InvestmentFunction --------*/
/*--------------------------------------------------------------------------*/

State * InvestmentFunction::get_State( void ) const {
 return( new InvestmentFunctionState( this ) );
}  // end( InvestmentFunction::get_State )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::put_State( const State & state ) {

 const auto & s = dynamic_cast< const InvestmentFunctionState & >( state );

 const bool global_pool_was_empty = global_pool.empty();

 global_pool.clone( s.global_pool );

 issue_State_mods( global_pool_was_empty );

}  // end( InvestmentFunction::put_State )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::put_State( State && state ) {

 // the cast is to an lvalue reference, so that state itself is moved from
 auto & s = dynamic_cast< InvestmentFunctionState & >( state );

 const bool global_pool_was_empty = global_pool.empty();

 global_pool.clone( std::move( s.global_pool ) );

 issue_State_mods( global_pool_was_empty );
}  // end( InvestmentFunction::put_State )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::issue_State_mods( bool was_empty ) {

 if( ! f_Observer )
  return;

 // If the global pool was not initially empty, issue a Modification telling
 // that all previous linearizations have been removed.

 if( ! was_empty )
  f_Observer->add_Modification( std::make_shared< C05FunctionMod >
                                ( this , C05FunctionMod::GlobalPoolRemoved ,
                                  Subset() , 0 , 0 ) );

 // Collect the indices of all linearizations that were added and issue the
 // Modification.

 Subset added;
 added.reserve( global_pool.size() );
 for( Index i = 0 ; i < global_pool.size() ; ++i )
  if( global_pool.is_linearization_there( i ) )
   added.push_back( i );

 if( ! added.empty() )
  f_Observer->add_Modification( std::make_shared< C05FunctionMod >
                                ( this , C05FunctionMod::GlobalPoolAdded ,
                                  std::move( added ) , 0 , 0 ) );
}  // end( InvestmentFunction::issue_State_mods )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::serialize_State
( netCDF::NcGroup & group , const std::string & sub_group_name ) const {

 if( ! sub_group_name.empty() ) {
  auto g = group.addGroup( sub_group_name );
  serialize_State( g );
  return;
 }

 group.putAtt( "type" , "InvestmentFunctionState" );
 global_pool.serialize( group );

}  // end( InvestmentFunction::serialize_State )

/*--------------------------------------------------------------------------*/
/*-------------- METHODS FOR MODIFYING THE InvestmentFunction --------------*/
/*--------------------------------------------------------------------------*/

void InvestmentFunction::remove_variable( Index i , ModParam issueMod ) {
 if( i >= v_x.size() )
  throw( std::logic_error( "InvestmentFunction::remove_variable: invalid "
                           "Variable index " + std::to_string( i ) + "." ) );

 auto var = v_x[ i ];
 const auto shift = remove_actives( { i } );

 if( ( ! f_Observer ) ||
     ( ! f_Observer->issue_mod( issueMod , Function::eModFVars ) ) )
  return;

 // Now issue the Modification, with the shift of fixing the Variable to 0
 // [see remove_actives()]
 f_Observer->add_Modification( std::make_shared< C05FunctionModVarsRngd >
                               ( this , Vec_p_Var( { var } ) ,
                                 Range( i , i + 1 ) , shift ,
                                 Observer::par2concern( issueMod ) ) ,
                               Observer::par2chnl( issueMod ) );

}  // end( InvestmentFunction::remove_variable( index ) )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::remove_variables( Range range , ModParam issueMod ) {

 range.second = std::min( range.second , Index( v_x.size() ) );
 if( range.second <= range.first )
  return;

 // the removed Variable are kept only for the Modification, if anyone
 // is there to receive it
 const bool issue = f_Observer &&
                    f_Observer->issue_mod( issueMod , Function::eModFVars );
 Vec_p_Var vars;
 if( issue )
  vars.assign( v_x.begin() + range.first , v_x.begin() + range.second );

 Subset removed;
 removed.reserve( range.second - range.first );
 for( Index i = range.first ; i < range.second ; ++i )
  removed.push_back( i );

 const auto shift = remove_actives( removed );

 // Now issue the Modification, with the shift of fixing the Variable to 0
 // [see remove_actives()]
 if( issue )
  f_Observer->add_Modification( std::make_shared< C05FunctionModVarsRngd >
                                ( this , std::move( vars ) , range , shift ,
                                  Observer::par2concern( issueMod ) ) ,
                                Observer::par2chnl( issueMod ) );

}  // end( InvestmentFunction::remove_variables( range ) )

/*--------------------------------------------------------------------------*/

template< class T >
static void compact( std::vector< T > & x ,
                     const InvestmentFunction::Subset & indices ) {

 InvestmentFunction::Index i = indices.front();
 auto xit = x.begin() + (i++);
 for( auto nit = ++(indices.begin()) ; nit != indices.end() ; ++i )
  if( *nit == i )
   ++nit;
  else
   *(xit++) = std::move( x[ i ] );

 for( ; i < x.size() ; ++i )
  *(xit++) = std::move( x[ i ] );

 x.resize( x.size() - indices.size() );
}

/*--------------------------------------------------------------------------*/

Function::FunctionValue InvestmentFunction::remove_actives(
                                                    const Subset & removed )
{
 const auto is_removed = [ & removed ]( Index i ) {
  return( std::binary_search( removed.begin() , removed.end() , i ) );
  };

 // the assets that go, those sized by a removed Variable: with the identity
 // mapping asset i is sized by the i-th active Variable
 const Index num_assets = v_asset_indices.size();
 Subset assets;
 for( Index j = 0 ; j < num_assets ; ++j )
  if( is_removed( v_asset_var_index.empty() ? j : v_asset_var_index[ j ] ) )
   assets.push_back( j );

 // an asset that stays cannot lose its baseline: refused before anything
 // is changed
 for( Index j = 0 ; j < v_asset_baseline_var_index.size() ; ++j )
  if( is_removed( v_asset_baseline_var_index[ j ] ) &&
      ( ! std::binary_search( assets.begin() , assets.end() , j ) ) )
   throw( std::logic_error( "InvestmentFunction::remove_variables: the active "
                            "Variable " +
                            std::to_string( v_asset_baseline_var_index[ j ] ) +
                            " is the baseline of the asset " +
                            std::to_string( j ) + ", which stays." ) );

 // the assets that go are fixed to 0, in the inner Block as in the cost
 // of the investment, before their data go
 const FunctionValue shift = assets.empty() ? 0 :
                             zero_investment( assets , removed );

 // the data of the assets that go, in every vector indexed by asset; one
 // shorter than the assets holds the default for those past its end
 const auto drop = [ & assets ]( auto & v ) {
  Subset in;
  for( auto j : assets )
   if( j < v.size() )
    in.push_back( j );
  if( ! in.empty() )
   compact( v , in );
  };

 if( ! assets.empty() ) {
  drop( v_asset_indices );
  drop( v_asset_type );
  drop( v_asset_setter_name );
  drop( v_asset_linearization_name );
  drop( v_asset_feasibility_cut );
  drop( v_cost );
  drop( v_disinvestment_cost );
  drop( v_max_investment );
  drop( v_max_disinvestment );
  drop( v_installed_quantity );
  drop( v_asset_var_index );
  drop( v_asset_baseline_var_index );
  for( auto & row : v_A )  // a column for each asset
   drop( row );
  }

 // the Variable of the assets that stay, and their baselines, move to the
 // positions they have once the removed ones are gone
 for( auto v : { & v_asset_var_index , & v_asset_baseline_var_index } )
  for( auto & k : *v )
   k -= std::lower_bound( removed.begin() , removed.end() , k ) -
        removed.begin();

 // the data indexed by active Variable
 const auto num_active = v_x.size();
 compact( v_x , removed );
 if( v_linearization.size() == num_active )
  compact( v_linearization , removed );
 global_pool.remove_variables( removed , num_active );

 // a linearization of the pool at x_j = 0 is one of the function without
 // x_j once its constant has moved by the shift
 if( std::isnan( shift ) )
  global_pool.invalidate();
 else
  if( shift != 0 )
   global_pool.shift_diagonal( shift );

 // the groups of assets are indexed by asset, so they no longer are: drop
 // them and let them be resolved again the next time the Blocks are updated
 v_asset_groups.clear();
 f_methods_resolved = false;
 f_blocks_are_updated = false;
 f_solver_changed = true;

 return( shift );

}  // end( InvestmentFunction::remove_actives )

/*--------------------------------------------------------------------------*/

Function::FunctionValue InvestmentFunction::zero_investment(
                               const Subset & assets , const Subset & removed )
{
 const auto is_removed = [ & removed ]( Index i ) {
  return( std::binary_search( removed.begin() , removed.end() , i ) );
  };
 const auto goes = [ & assets ]( Index j ) {
  return( std::binary_search( assets.begin() , assets.end() , j ) );
  };

 // the cost of the investment of the assets that go, at 0: their baseline
 // is a datum, or an active Variable that goes too, and so is 0; one that
 // stays makes the cost depend on it, and the shift is not known
 FunctionValue cost = 0;
 for( const auto j : assets ) {
  double baseline = get_installed_quantity( j );
  if( ! v_asset_baseline_var_index.empty() ) {
   if( ! is_removed( v_asset_baseline_var_index[ j ] ) )
    return( NaN );
   baseline = 0;
   }
  cost += get_cost( j ) * std::max( - baseline , 0.0 ) +
          get_disinvestment_cost( j ) * std::max( baseline , 0.0 );
  }

 if( v_Block.empty() || ( ! v_Block.front() ) || v_pieces.empty() )
  return( NaN );

 // the investment in the assets that go is written as 0 in every piece, by
 // the setters of their groups, the other size of a pair that stays keeping
 // its value; the inner Block is locked as compute() does
 const auto inner = v_Block.front();
 const bool owned = inner->is_owned_by( f_id );
 if( ( ! owned ) && ( ! inner->lock( f_id ) ) )
  return( NaN );
 struct Unlock {
  Block * block;
  const void * id;
  ~Unlock() { if( block ) block->unlock( id ); }
  } unlock{ owned ? nullptr : inner , f_id };

 try {
  FlagGuard ignore_modifications( f_ignore_modifications , true );
  resolve_asset_methods();

  for( const auto & group : v_asset_groups ) {
   Subset indices;
   std::vector< double > first;
   std::vector< double > second;
   for( Index k = 0 ; k < group.assets.size() ; ++k ) {
    const auto a = group.assets[ k ];
    const bool pair = group.pair_setter != nullptr;
    const auto b = pair ? group.second_assets[ k ] : a;
    if( ( ! goes( a ) ) && ( ! ( pair && goes( b ) ) ) )
     continue;
    indices.push_back( group.indices[ k ] );
    first.push_back( goes( a ) ? 0 : get_var_value( asset_var( a ) ) );
    if( pair )
     second.push_back( goes( b ) ? 0 : get_var_value( asset_var( b ) ) );
    }
   if( indices.empty() )
    continue;

   const bool ordered = std::is_sorted( indices.begin() , indices.end() );
   for( Index i = 0 ; i < get_number_investment_sub_blocks() ; ++i ) {
    const auto piece = get_piece( i );
    if( ! piece )
     return( NaN );
    if( group.pair_setter )
     std::invoke( *group.pair_setter , piece , Block::MF_dbl_sp( first ) ,
                  Block::MF_dbl_sp( second ) , Subset( indices ) , ordered ,
                  eNoBlck , eNoBlck );
    else
     std::invoke( *group.setter , piece , Block::MF_dbl_sp( first ) ,
                  Subset( indices ) , ordered , eNoBlck , eNoBlck );
    }
   }
  }
 catch( const std::exception & ) {
  return( NaN );
  }

 // the value is w ( v + l ) [see scale_diagonal_by_weight()]
 return( - inner->get_objective_weight() * cost );

}  // end( InvestmentFunction::zero_investment )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::remove_variables( Subset && indices , bool ordered ,
                                           ModParam issueMod ) {

 const bool all = indices.empty();
 if( all ) {      // removing *all* Variables
  if( v_x.empty() )       // there is no Variable to be removed
   return;                // cowardly (and silently) return
  for( Index i = 0 ; i < v_x.size() ; ++i )
   indices.push_back( i );
  }
 else {           // removing *some* Variables
  if( ! ordered )
   std::sort( indices.begin() , indices.end() );

  if( indices.back() >= v_x.size() )  // the last name is wrong
   throw( std::invalid_argument( "InvestmentFunction::remove_variables: wrong "
                                 "Variable index in the Subset indices." ) );
  }

 Vec_p_Var vars;
 vars.reserve( indices.size() );
 for( auto nm : indices )
  vars.push_back( v_x[ nm ] );

 const auto shift = remove_actives( indices );

 // Now issue the Modification: an empty subset if all were removed, the
 // shift that of fixing the Variable to 0 [see remove_actives()], and
 // indices is ordered.
 if( f_Observer && f_Observer->issue_mod( issueMod , Function::eModFVars ) )
  f_Observer->add_Modification( std::make_shared< C05FunctionModVarsSbst >
                                ( this , std::move( vars ) ,
                                  all ? Subset() : std::move( indices ) ,
                                  true , shift ,
                                  Observer::par2concern( issueMod ) ) ,
                                Observer::par2chnl( issueMod ) );

}  // end( InvestmentFunction::remove_variables( subset ) )

/*--------------------------------------------------------------------------*/
/*------------ METHODS FOR Saving THE DATA OF THE InvestmentFunction -------*/
/*--------------------------------------------------------------------------*/

void InvestmentFunction::serialize( netCDF::NcGroup & group ,
                                    const Block * inner ) const {

 Block::serialize( group );

 // in the single-component format the group is that of the InvestmentBlock,
 // which has already written the number of assets and their lower bounds
 const auto num_assets = v_asset_indices.size();
 auto NumAssets = group.getDim( "NumAssets" );
 if( NumAssets.isNull() )
  NumAssets = group.addDim( "NumAssets" , num_assets );

 ::serialize( group , "Assets" , netCDF::NcUint() , NumAssets ,
              v_asset_indices );

 ::serialize( group , "AssetType" , netCDF::NcUint() , NumAssets ,
              v_asset_type );

 // the names worked out of the classes are not written [see
 // set_asset_names()], so that the instance is written as it was read
 if( ! f_derived_names ) {
  ::serialize( group , "AssetSetter" , NumAssets , v_asset_setter_name );
  ::serialize( group , "AssetLinearization" , NumAssets ,
               v_asset_linearization_name );
  }

 if( ! v_asset_feasibility_cut.empty() )
  ::serialize( group , "AssetFeasibilityCut" , netCDF::NcUint() , NumAssets ,
               v_asset_feasibility_cut );

 // asset -> active-variable mapping: written only if non-identity (non-empty)
 if( ! v_asset_var_index.empty() )
  ::serialize( group , "AssetVarIndex" , netCDF::NcUint() , NumAssets ,
               v_asset_var_index );

 if( ! v_asset_baseline_var_index.empty() )
  ::serialize( group , "AssetBaselineVarIndex" , netCDF::NcUint() , NumAssets ,
               v_asset_baseline_var_index );

 ::serialize( group , "Cost" , netCDF::NcDouble() , NumAssets , v_cost );

 ::serialize( group , "DisinvestmentCost" , netCDF::NcDouble() , NumAssets ,
              v_disinvestment_cost );

 if( ! v_max_investment.empty() )
  ::serialize( group , "MaxInvestment" , netCDF::NcDouble() , NumAssets ,
               v_max_investment );

 if( ! v_max_disinvestment.empty() )
  ::serialize( group , "MaxDisinvestment" , netCDF::NcDouble() , NumAssets ,
               v_max_disinvestment );

 if( ! v_installed_quantity.empty() )
  ::serialize( group , "InstalledQuantity" , netCDF::NcDouble() , NumAssets ,
               v_installed_quantity );

 if( ! v_A.empty() ) {
  // Serialize the linear constraints

  const auto num_constraints = v_A.size();
  auto NumConstraints = group.addDim( "NumConstraints" , num_constraints );

 ::serialize( group , "Constraints_LowerBound" , netCDF::NcDouble() ,
              NumConstraints , v_constraints_lower_bound );

 ::serialize( group , "Constraints_UpperBound" , netCDF::NcDouble() ,
              NumConstraints , v_constraints_upper_bound );

  auto Constraints_A = group.addVar( "Constraints_A" , netCDF::NcDouble() ,
                                     { NumConstraints , NumAssets } );

  for( Index i = 0 ; i < num_constraints ; ++i )
   Constraints_A.putVar( { i , 0 } , { 1 , num_assets } , v_A[ i ].data() );
 }

 if( inner ) {
  auto inner_block_group = group.addGroup( BLOCK_NAME );
  inner->serialize( inner_block_group );
 }
}

/*--------------------------------------------------------------------------*/
/*-------- METHODS DESCRIBING THE BEHAVIOR OF THE InvestmentFunction -------*/
/*--------------------------------------------------------------------------*/

int InvestmentFunction::compute( bool changedvars ) {

 // the estimate given to the Solver of the inner Block [see
 // set_value_estimate()] serves this compute() only: whatever way out it
 // takes, the Solver is left with none, which changes nothing after its
 // compute()
 struct Forget {
  const InvestmentFunction * f;
  ~Forget() {
   if( const auto solver = f->get_inner_solver() )
    solver->set_value_estimate();
   }
  } forget_estimate{ this };

 // First, handle the events that happens at the beginning of compute(),
 // which see no value and no linearization, those of the previous one not
 // being of this compute()

 {
  struct AtBeginning {
   bool & f;
   explicit AtBeginning( bool & b ) : f( b ) { f = true; }
   ~AtBeginning() { f = false; }
   } at_beginning( f_at_beginning );

  for( auto & event : v_events[ eAtTheBeginning ] ) {
   auto result = event();
   switch( result ) {
    case( ThinComputeInterface::eStopOK ):
     return( kOK );
    case( ThinComputeInterface::eStopError ):
     return( kError );
   }
  }
 }

 // with nothing changed since the last solve, neither the point, nor the
 // inner Block, nor its Solver or the parameters of the latter (an
 // accuracy, a cutoff, a time, as a BundleSolver gives before evaluating
 // the same point again), the status of the last solve is the answer only
 // if it is a final one: after a stop on a limit, or an error, the Solver
 // is asked again, so that it can go on from where it stopped
 if( ( ! changedvars ) && f_blocks_are_updated && ( ! f_solver_changed ) &&
     ( ( f_solver_status == kOK ) ||
       ( f_solver_status == Solver::kUnbounded ) ||
       ( f_solver_status == Solver::kInfeasible ) ) )
  if( const auto solver = get_inner_solver() ;
      solver && ( solver == f_last_solver ) ) {
   add_scaled_parameters();
   if( ! f_CC_changed )
    return( f_solver_status );
   }

 output_variable_values();

 f_has_diagonal_linearization = false;
 f_has_farkas_linearization = false;
 f_has_value = false;

 f_violated_constraint = { Inf< Index >() , eLHS };
 if( ! constraints_are_satisfied() ) {  // the linear constraints are
                                       // not satisfied
  f_has_value = true;
  f_value = f_bound = worst_value();
  output_function_value();
  // what a call with nothing changed returns
  f_solver_status = kOK;
  return( f_solver_status );
 }

 if( v_Block.empty() || ( ! v_Block.front() ) )
  throw( std::logic_error( "InvestmentFunction::compute: there must be at "
                           "least one sub-Block, but there is none." ) );

 // lock the inner Block

 bool owned = v_Block.front()->is_owned_by( f_id );
 if( ( ! owned ) && ( ! v_Block.front()->lock( f_id ) ) ) {
  f_solver_status = kError; // If this does not work, this is clearly an error.
  return( f_solver_status );
  }

 // the inner Block is unlocked on every way out of here, a throw of this
 // function or of the Solver it calls included
 struct Unlock {
  Block * block;
  const void * id;
  ~Unlock() { if( block ) block->unlock( id ); }
  } unlock{ owned ? nullptr : v_Block.front() , f_id };

 // the pieces of the inner Block, set with it [see set_pieces()]: fix the
 // investment in each piece, solve the inner Block and read value and
 // linearization off its Solver. What a TwoStageStochasticBlock adds is only
 // that its pieces are its leaves, and that the value it returns is already
 // the expected one over the scenarios; what a Solver that simulates a
 // policy adds is that the linearization is read out of each simulation
 if( v_pieces.empty() )
  throw( std::invalid_argument( "InvestmentFunction::compute: the inner "
                                "Block has no piece." ) );

 // what a call with nothing changed returns, whichever way the computation
 // ended
 f_solver_status = compute_pieces( changedvars );
 return( f_solver_status );
}

/*--------------------------------------------------------------------------*/

int InvestmentFunction::compute_pieces( bool changedvars ) {

 // Since the inner Solver may need to lock the inner Block, the
 // InvestmentFunction lends its identity to the inner Solver.

 auto solver = get_inner_solver();
 if( ! solver )
  throw( std::logic_error( "InvestmentFunction::compute: the inner Block "
                           "has no Solver, or its first Solver is not a "
                           "CDASolver: the ComputeConfig of the "
                           "InvestmentFunction gives it one" ) );

 // the Solver gets its identity back on every way out of here, a throw
 // included; the give_back() below gives it back before the events at the
 // end
 Solver::LentId lent( solver , f_id );

 // the Modification of the inner Block are ignored until the linearization
 // is read, and the flag is put back on every way out, errors included
 FlagGuard ignore_modifications( f_ignore_modifications , true );

 if( changedvars || ( ! f_blocks_are_updated ) ) {
  // Update the Blocks.

  try {
   update_blocks();
  }
  catch( const std::exception & e ) {
   // An error occurred while updating the Blocks.
   report( std::string( "InvestmentFunction::compute_pieces(): an error "
                        "occurred while updating the Blocks: '" ) +
           e.what() + "'" );
   f_value = worst_value();
   output_function_value();
   return( kError );
  }
 }

 // Optimization phase. A Solver whose result is the mean of the solutions
 // of several problems [see eEverySolution] calls the event after each of
 // them, and the linearization is read out of each, in the Block that holds
 // it, while it is there: the Solver calls the events one at a time. A
 // Solver that has no such event gives a single solution
 Index num_solutions = 0;
 std::vector< double > solution_linearization;
 std::string event_failure;
 const auto event_id = ( f_compute_linearization &&
                         ( solver->max_event_number() > eEverySolution ) ) ?
  solver->set_event_handler( eEverySolution , [ & ]() -> int {
   try {
    const auto root = solver->get_solution_Block();
    if( solution_linearization.empty() )
     solution_linearization.assign( v_x.size() , 0 );
    for( Index i = 0 ; i < get_number_investment_sub_blocks() ; ++i )
     add_asset_linearization( i , solution_linearization , false , root );
    ++num_solutions;
    return( eContinue );
    }
   catch( const std::exception & e ) {
    event_failure = e.what();
    return( eStopError );
    }
   } ) : Inf< EventID >();

 // the parameters given to this InvestmentFunction for the Solver, the
 // accuracy and the cutoffs in its units among them, as in LagBFunction
 push_parameters( solver );

 f_solver_status = solver->compute();
 f_last_solver = solver;
 f_solver_changed = false;

 if( event_id < Inf< EventID >() )
  solver->reset_event_handler( eEverySolution , event_id );

 if( ! event_failure.empty() ) {
  report( "InvestmentFunction::compute(): an error occurred while updating "
          "the linearization: '" + event_failure + "'" );
  f_value = worst_value();
  output_function_value();
  f_solver_status = kError;
  return( f_solver_status );
  }

 // a provably unbounded inner Block is an answer, not an error, as for
 // LagBFunction and BendersBFunction [see Solver::kUnbounded]: the value is
 // the opposite of the worst one, whether or not the Solver also has a
 // solution, and there is no linearization of an unbounded value to read
 if( f_solver_status == Solver::kUnbounded ) {
  f_value = f_bound = -worst_value();
  f_has_value = true;
  output_function_value();
  return( f_solver_status );
  }

 // a Solver may leave a point behind along with its proof of infeasibility,
 // as HiGHS does after its interior point method: the status says which of
 // the two answers it is. A *provably* infeasible inner subproblem is an
 // answer at the worst value, not an error, as done above for violated
 // linear constraints
 if( f_solver_status == Solver::kInfeasible ) {
  f_value = worst_value();
  output_function_value();
  read_farkas_linearization( solver );
  // with no certificate to read the cut from, the phase one, if any, gives
  // it, as in BendersBFunction [see set_phase_one()]
  if( ! f_has_farkas_linearization )
   phase_one_cut();
  return( Solver::kInfeasible );
  }

 // the two estimates of the value are the bounds of the Solver, whatever its
 // status, as in BendersBFunction; infinite is "not known", save after kOK,
 // which Solver.h allows only with both finite and within the accuracy: a
 // bound the Solver does not give (a LagrangianDualSolver stopped on its
 // estimate of the gap, a simulation) is then the other one
 const bool minimize =
   ( get_inner_block_objective_sense() == Objective::eMin );
 f_value = minimize ? solver->get_ub() : solver->get_lb();
 f_bound = minimize ? solver->get_lb() : solver->get_ub();
 const bool has_value = std::abs( f_value ) < Inf< FunctionValue >();
 const bool has_bound = std::abs( f_bound ) < Inf< FunctionValue >();
 if( f_solver_status == kOK ) {
  if( ! has_bound )
   f_bound = f_value;
  else if( ! has_value )
   f_value = f_bound;
  }

 if( ( ! has_value ) && ( ! has_bound ) ) {
  output_function_value();

  // a Solver stopped short (out of time, say) is not in error: nothing is
  // known of the value, whose two estimates are infinite
  if( ( f_solver_status > kOK ) && ( f_solver_status < kError ) ) {
   f_has_value = true;
   return( f_solver_status );
   }

  // the Solver of the inner Block gave no value and no proof that there is
  // none: which of the two it was is said, the kError that reaches the
  // caller telling neither the status nor which Solver returned it
  report( "InvestmentFunction::compute(): " + solver->classname() +
          " on the inner Block returned status " +
          std::to_string( f_solver_status ) + " with no value, no bound "
          "and no proof of infeasibility" );

  return( kError );
 }

 // the linearization needs the dual solution, and the primal one with a
 // UnitBlock asset [see update_linearization()], unless they came one at a
 // time [see eEverySolution], and its constant the bound: lacking them, the
 // point has a value and no linearization, as in BendersBFunction
 const bool linearization =
   f_compute_linearization &&
   ( std::abs( f_bound ) < Inf< FunctionValue >() ) &&
   ( num_solutions || v_asset_type.empty() ||
     ( solver->has_dual_solution() &&
       ( solver->has_var_solution() ||
	 ( std::find( v_asset_type.begin() , v_asset_type.end() ,
		      eUnitBlock ) ==
	   v_asset_type.end() ) ) ) );

 // Compute the linearization if required

 reset_linearization();
 if( linearization ) {
  try {
   // the value function is the sum of the contributions of the sub-Blocks
   // that carry the investment, and so is its linearization: they have to be
   // read one by one, exactly as update_blocks() writes the investment into
   // each of them. With a single UCBlock inside there is one of them; with a
   // TwoStageStochasticBlock there is one per scenario, all solved at once by
   // the same Solver but each holding its own duals, and reading only the
   // first one would return the investment cost alone wherever the other
   // scenarios are the binding ones. Out of a Solver that gave several
   // solutions it has been read already, one solution at a time
   if( num_solutions ) {
    v_linearization = std::move( solution_linearization );
    for( auto & g : v_linearization )
     g /= num_solutions;
    }
   else
    for( Index i = 0 ; i < get_number_investment_sub_blocks() ; ++i )
     update_linearization( i );
  }
  catch( const std::exception & e ) {
   // An error occurred while updating the linearization.
   report( std::string( "InvestmentFunction::compute(): an error "
                        "occurred while updating the linearization: '" ) +
           e.what() + "'" );
   output_function_value();
   // without a linearization the caller can do nothing with this point, and
   // the status of the solve would tell it all went well; it is also what a
   // call with nothing changed returns, so it is the status that is set
   f_solver_status = kError;
   return( f_solver_status );
  }
 }

 ignore_modifications.restore();

 // Consider the linear term of the objective (investment/transition cost;
 // baseline-aware, see add_linear_term())

 FunctionValue linear_term = 0;
 add_linear_term( linear_term , v_linearization );
 f_value += linear_term;
 f_bound += linear_term;

 lent.give_back();

 // w * F: scale the diagonal value and linearization by the component weight
 scale_diagonal_by_weight();

 // At this point, if a linearization has been computed, then a diagonal
 // linearization is available.
 f_has_diagonal_linearization = linearization;

 f_has_value = true;

 // Finally, handle the events that happens at the end of compute()

 for( auto & event : v_events[ eBeforeTermination ] ) {
  auto result = event();
  switch( result ) {
   case( ThinComputeInterface::eStopOK ):
    return( kOK );
   case( ThinComputeInterface::eStopError ):
    return( kError );
  }
 }

 output_function_value();

 return( f_solver_status );
}  // end( InvestmentFunction::compute_pieces )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::read_farkas_linearization( CDASolver * solver ) {

 // the point is outside the domain, and saying only that leaves whoever
 // asked with nothing to cut it away with: the master would propose the
 // same direction again. The infeasibility certificate is the vertical
 // linearization, and it is read exactly as the diagonal one is, the Solver
 // writing the dual ray where the optimal duals go
 if( ( ! f_compute_linearization ) || ( ! solver->has_dual_direction() ) )
  return;

 // what the Solver does not write stays NaN [see forget_inner_duals()]
 forget_inner_duals();
 solver->get_dual_direction();

 /* The value of the certificate is one number over the whole inner Block,
  * and it is summed out of the Block itself. The Solver has a number of its
  * own [CDASolver::get_dual_direction_value()] and it is NOT this one: what
  * a :MILPSolver hands over there is the violation of the aggregated
  * constraint at the point its algorithm stopped at, while what the cut
  * needs is the value of the certificate, each bound taken on the side its
  * multiplier points at. A :MILPSolver writes them all: the sum is NaN when
  * the inner Block is solved by pieces and the Solver of some has no duals to
  * write, and then whoever has put them together, as a LagrangianDualSolver,
  * is the only one that can have the value of the certificate. */

 reset_linearization();
 try {
  for( Index i = 0 ; i < get_number_investment_sub_blocks() ; ++i )
   update_linearization( i , true );
  auto farkas = compute_farkas_value();
  if( std::isnan( farkas ) && solver->has_dual_direction_value() )
   farkas = solver->get_dual_direction_value();

  /* A certificate is a certificate only if it is positive here: the inner
   * Block is proved infeasible at this point by F( x ) > 0, and F( x ) <= 0
   * is what cuts the point away. A non-positive value is no usable proof,
   * the degenerate ray of an empty variable domain in particular, whose
   * multipliers are all zero; claiming a cut out of it would hand the
   * master the empty statement 0 <= 0. */
  if( farkas > 0 ) {
   f_farkas_value = farkas;
   f_has_farkas_linearization = true;
   }
  }
 catch( const std::exception & e ) {
  report( std::string( "InvestmentFunction::compute(): an error occurred "
                       "while updating the certificate: '" ) + e.what() +
          "'" );
  }
}  // end( InvestmentFunction::read_farkas_linearization )

/*--------------------------------------------------------------------------*/

static RealObjective::OFValue get_recours_obj( const Block * blck ,
                                                double w ) {
 RealObjective::OFValue rv = 0;
 if( auto obj = dynamic_cast< RealObjective * >( blck->get_objective() ) )
  rv = w * obj->get_constant_term();
 for( const auto bk : blck->get_nested_Blocks() )
  rv += get_recours_obj( bk , w * bk->get_objective_weight() );

 return( rv );
};

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

Function::FunctionValue InvestmentFunction::get_constant_term( void ) const
{
 // w * F: the recourse-objective constant is part of the value and scales by
 // the component weight, that of the Objective of the inner Block (it does
 // not flow through f_value), and the constant of each Block inside by the
 // weights along the path to it, as the Solver of the inner Block counts it
 if( auto bk = get_nested_Block( 0 ) )
  return( get_recours_obj( bk , bk->get_objective_weight() ) );
 return( 0 );
}

/*--------------------------------------------------------------------------*/

bool InvestmentFunction::is_convex( void )
{
 // the operational cost is a convex function of the investment if it is a
 // minimum, and if the inner problem is convex, which cannot be checked here
 if( v_Block.empty() || ( ! v_Block.front() ) ||
     ( get_inner_block_objective_sense() == Objective::eMax ) )
  return( false );

 // c ( x - x_bar )^+ + d ( x_bar - x )^+ is convex if and only if c + d >= 0
 // for every asset, the costs being per asset and not per Variable
 for( Index i = 0 ; i < v_asset_indices.size() ; ++i )
  if( get_cost( i ) + get_disinvestment_cost( i ) < 0 )
   return( false );

 return( true );
 }

/*--------------------------------------------------------------------------*/

bool InvestmentFunction::is_concave( void )
{
 // symmetric to is_convex(): the operational cost has to be a maximum, and
 // c ( x - x_bar )^+ + d ( x_bar - x )^+ is concave if and only if
 // c + d <= 0
 if( v_Block.empty() || ( ! v_Block.front() ) ||
     ( get_inner_block_objective_sense() != Objective::eMax ) )
  return( false );

 for( Index i = 0 ; i < v_asset_indices.size() ; ++i )
  if( get_cost( i ) + get_disinvestment_cost( i ) > 0 )
   return( false );

 return( true );
 }

/*--------------------------------------------------------------------------*/

bool InvestmentFunction::has_linearization( bool diagonal )
{
 if( f_at_beginning )  // none of this compute() yet
  return( false );

 if( diagonal ) {
  f_diagonal_linearization_required = true;
  return( f_has_diagonal_linearization );
  }
 f_diagonal_linearization_required = false;

 // the certificate is already in v_linearization, put there by the same
 // chain that writes the diagonal one
 if( f_has_farkas_linearization )
  return( true );

 // the gradient of the violated constraint, if any
 return( f_violated_constraint.first < Inf< Index >() );
}  // end( InvestmentFunction::has_linearization )


/*--------------------------------------------------------------------------*/

bool InvestmentFunction::compute_new_linearization( bool diagonal )
{
 // the certificate of infeasibility is the one vertical linearization there
 // is, and has_linearization( false ) has given it already
 if( diagonal || f_has_farkas_linearization )
  return( false );
 return( ! constraints_are_satisfied() );
 }

/*--------------------------------------------------------------------------*/

void InvestmentFunction::store_linearization( Index name , ModParam issueMod )
{
 if( name >= global_pool.size() )
  throw( std::invalid_argument( "InvestmentFunction::store_linearization: "
                                "invalid global pool name: " +
                                std::to_string( name ) ) );

 // the linearization that has_linearization() said, which has to be there
 if( ! ( f_diagonal_linearization_required ? f_has_diagonal_linearization
         : ( f_has_farkas_linearization ||
             ( f_violated_constraint.first < Inf< Index >() ) ) ) )
  throw( std::logic_error( "InvestmentFunction::store_linearization: the "
                           "last compute() gave no linearization of the "
                           "kind asked for" ) );

 std::vector< double > scratch;
 global_pool.store( get_linearization_constant() ,
		    current_linearization( scratch ) , name ,
		    f_diagonal_linearization_required );

 issue_pool_mod( C05FunctionMod::GlobalPoolAdded , Subset( { name } ) ,
                 issueMod );

 } // end InvestmentFunction::store_linearization( Index )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::store_combination_of_linearizations
( c_LinearCombination & coefficients , Index name , ModParam issueMod ) {

 global_pool.store_combination_of_linearizations( coefficients , name ,
                                                  AAccMlt );

 issue_pool_mod( C05FunctionMod::GlobalPoolAdded , Subset( { name } ) ,
                 issueMod );

}  // end( InvestmentFunction::store_combination_of_linearizations )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::delete_linearization( const Index name ,
                                               ModParam issueMod ) {
 global_pool.delete_linearization( name );

 issue_pool_mod( C05FunctionMod::GlobalPoolRemoved , Subset( { name } ) ,
                 issueMod );
}  // end( InvestmentFunction::delete_linearization )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::delete_linearizations( Subset && which ,
                                                bool ordered ,
                                                ModParam issueMod ) {
 global_pool.delete_linearizations( which , ordered );

 issue_pool_mod( C05FunctionMod::GlobalPoolRemoved , std::move( which ) ,
                 issueMod );
}

/*--------------------------------------------------------------------------*/

void InvestmentFunction::issue_pool_mod( int type , Subset && which ,
                                         ModParam issueMod ) {
 if( ( ! f_Observer ) ||
     ( ! f_Observer->issue_mod( issueMod , Function::eModFValues ) ) )
  return;

 f_Observer->add_Modification( std::make_shared< C05FunctionMod >
                               ( this , type , std::move( which ) , 0 ,
                                 Observer::par2concern( issueMod ) ) ,
                               Observer::par2chnl( issueMod ) );
}  // end( InvestmentFunction::issue_pool_mod )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::get_linearization_coefficients
( FunctionValue * g , Range range , Index name ) {

 range.second = std::min( range.second , Index( v_x.size() ) );
 if( range.second <= range.first )
  return;

 if( name != Inf< Index >() ) {
  // Linearization from the global pool
  global_pool.get_linearization_coefficients( g , range , name );
  return;
 }

 std::vector< double > scratch;
 const auto & linearization = current_linearization( scratch );
 for( Index i = range.first ; i < range.second ; ++i )
  g[ i - range.first ] = linearization[ i ];
}  // end( InvestmentFunction::get_linearization_coefficients( * , range ) )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::get_linearization_coefficients
( FunctionValue * g , c_Subset & subset , const bool ordered , Index name ) {

 if( name != Inf< Index >() ) {
  // Linearization from the global pool
  global_pool.get_linearization_coefficients( g , subset , ordered , name );
  return;
 }

 std::vector< double > scratch;
 const auto & linearization = current_linearization( scratch );
 Index k = 0;
 for( auto i : subset )
  g[ k++ ] = linearization[ i ];
}  // end( InvestmentFunction::get_linearization_coefficients( * , subset ) )

/*--------------------------------------------------------------------------*/

Function::FunctionValue
InvestmentFunction::get_linearization_constant( Index name ) {

 if( name != Inf< Index >() )
  // Linearization from the global pool
  return( global_pool.get_linearization_constant( name ) );

 // Linearization just computed and not in the global pool yet.

 if( f_diagonal_linearization_required || f_has_farkas_linearization ) {
  // Diagonal linearization, or vertical one out of the infeasibility
  // certificate. F is affine in the design and the cut is F <= 0, so the
  // constant of the latter follows from the value of F exactly as that of
  // the former follows from the bound on the value of the Function
  auto alpha = f_diagonal_linearization_required ? f_bound : f_farkas_value;
  for( Index i = 0 ; i < v_linearization.size() ; ++i )
   alpha -= v_linearization[ i ] * get_var_value( i );

  return( alpha );
  }

 // Vertical linearization out of a violated implicit constraint
 assert( f_violated_constraint.first < v_A.size() );
 const auto i = f_violated_constraint.first;
 return( f_violated_constraint.second == eLHS ?
         v_constraints_lower_bound[ i ] : - v_constraints_upper_bound[ i ] );
}  // end( InvestmentFunction::get_linearization_constant )

/*--------------------------------------------------------------------------*/

Function::FunctionValue InvestmentFunction::get_value( void )
{
 if( has_value() )
  return( f_value );

 return( worst_value() );

 }  // end ( InvestmentFunction::get_value )

/*--------------------------------------------------------------------------*/

double InvestmentFunction::compute_linear_constraint_value( Index i ) const {
 // per-asset semantics: column j multiplies the variable of ASSET j
 double value = 0;
 for( Index j = 0 ; j < v_A[ i ].size() ; ++j )
  value += v_A[ i ][ j ] * get_var_value( asset_var( j ) );
 return( value );
}

/*--------------------------------------------------------------------------*/

bool InvestmentFunction::constraints_are_satisfied( void ) {

 // a side is violated only if the relative violation exceeds
 // f_constraints_tolerance (with the standard "max(1, |rhs|)" denominator
 // to handle zero/tiny bounds)
 const auto violated = [ this ]( double violation , double bound ) {
  return( ( violation > 0 ) &&
          ( violation / std::max( 1.0 , std::abs( bound ) ) >
            f_constraints_tolerance ) );
  };

 Index start = 0;
 if( f_violated_constraint.first < Inf< Index >() )
  start = f_violated_constraint.first + 1;

 for( Index i = start ; i < v_A.size() ; ++i ) {
  const auto value = compute_linear_constraint_value( i );
  const auto lower = v_constraints_lower_bound[ i ];
  const auto upper = v_constraints_upper_bound[ i ];

  if( violated( lower - value , lower ) ) {
   f_violated_constraint = { i , eLHS };
   return( false );
   }

  if( violated( value - upper , upper ) ) {
   f_violated_constraint = { i , eRHS };
   return( false );
   }
  }

 return( true );
} // end ( InvestmentFunction::constraints_are_satisfied )

/*--------------------------------------------------------------------------*/
/*-------------------- Methods for handling Modification -------------------*/
/*--------------------------------------------------------------------------*/

void InvestmentFunction::add_Modification( sp_Mod mod ,
                                           Observer::ChnlName chnl ) {
 if( f_ignore_modifications )
  return;

 // a group is what its parts are, one at a time
 if( const auto gmod = std::dynamic_pointer_cast< GroupModification >( mod ) )
  {
  for( const auto & submod : gmod->sub_Modifications() )
   add_Modification( submod , chnl );
  return;
  }

 // whatever has changed, the inner Block is solved again by the next
 // compute(), and the investment written in it again, out of the names of
 // the methods resolved again (they may depend on the inner Block, when
 // they are worked out of the classes of its units)
 f_solver_changed = true;
 f_blocks_are_updated = false;
 v_asset_groups.clear();
 f_methods_resolved = false;

 if( v_Block.empty() || ( ! v_Block.front() ) ) {
  send_nuclear_modification( chnl );
  return;
  }

 // the value is w ( v + l ), with v that of the inner Block: with w == 0
 // nothing changes
 const auto w = v_Block.front()->get_objective_weight();
 if( w == 0 )
  return;

 // a change of the value that is known exactly, as that of the constant of
 // an Objective inside, moves the diagonal linearizations of the global
 // pool by as much [see GlobalPool::shift_diagonal()]
 if( const auto shift = exact_shift( *mod ) ; ! std::isnan( shift ) ) {
  if( shift == 0 )
   return;
  auto names = global_pool.shift_diagonal( shift );
  if( f_Observer ) {
   const bool none = names.empty();
   f_Observer->add_Modification( std::make_shared< C05FunctionMod >(
                                  this , none ? C05FunctionMod::NothingChanged
                                              : C05FunctionMod::AlphaChanged ,
                                  std::move( names ) , shift ) , chnl );
   }
  return;
  }

 /* Otherwise the value moves as the optimal value of the inner Block does,
  * as LagBFunction has it [see FunctionMod::shift_of()], and opposite to it
  * if w < 0. A value that can only go up (+INF) leaves valid the
  * linearizations of a convex InvestmentFunction, which are below it, and
  * also its vertical ones, since the domain cannot grow; one that can only
  * go down does the same for a concave one, whose linearizations are above
  * it. In any other case the global pool is emptied. */

 const bool maximum = ( get_inner_block_objective_sense() == Objective::eMax );
 auto shift = FunctionMod::shift_of( *mod , maximum );
 if( std::isnan( shift ) ) {
  send_nuclear_modification( chnl );
  return;
  }
 if( w < 0 )
  shift = - shift;

 const bool below = ( maximum == ( w < 0 ) );
 const bool valid = below ? ( shift > 0 ) : ( shift < 0 );
 if( ! valid )
  global_pool.invalidate();

 if( f_Observer ) {
  const auto type = valid ? C05FunctionMod::NothingChanged
                          : C05FunctionMod::GlobalPoolRemoved;
  f_Observer->add_Modification( std::make_shared< C05FunctionMod >(
                                 this , type , Subset() , shift ) , chnl );
  }

}  // end( InvestmentFunction::add_Modification )

/*--------------------------------------------------------------------------*/

Function::FunctionValue InvestmentFunction::exact_shift(
                                           const Modification & mod ) const
{
 const auto fmod = dynamic_cast< const FunctionMod * >( & mod );
 if( ( ! fmod ) || ( ! fmod->function() ) ||
     ( ! ( std::abs( fmod->shift() ) < Inf< FunctionValue >() ) ) )
  return( NaN );

 const auto objective = dynamic_cast< const Objective * >(
                                         fmod->function()->get_Observer() );
 if( ! objective )
  return( NaN );

 // the weights from the Block of the Objective up to the inner Block, both
 // included, as the Solver of the inner Block counts them [see
 // Block::get_objective_weight()]; a Block inside the Function of an
 // Objective is not reached that way
 const auto inner = v_Block.front();
 const auto block = objective->get_Block();
 for( const Block * b = block ; b ; b = b->get_f_Block() ) {
  if( b == inner )
   return( block->get_objective_weight( inner ) *
           inner->get_objective_weight() * fmod->shift() );
  if( dynamic_cast< const Function * >( b->get_f_Block() ) )
   return( NaN );
  }

 return( NaN );

}  // end( InvestmentFunction::exact_shift )

/*--------------------------------------------------------------------------*/
/*---------------- PRIVATE METHODS OF THE InvestmentFunction ---------------*/
/*--------------------------------------------------------------------------*/

int InvestmentFunction::get_inner_block_objective_sense() const {
 if( v_Block.empty() || ( ! v_Block.front() ) )
  return( Objective::eUndef );
 if( const auto piece = get_piece( 0 , 0 ) )
  return( piece->get_objective_sense() );
 // an inner Block with no piece is an error that compute() reports at the
 // worst value, whose sign is asked here: the inner Block answers for its
 // sub-Blocks, so that the report does not fail in turn
 return( v_Block.front()->get_objective_sense() );
}

/*--------------------------------------------------------------------------*/

Block * InvestmentFunction::get_piece( Index i , Block * root ) const {
 if( i >= v_pieces.size() )
  return( nullptr );
 return( v_pieces[ i ].get_element< Block >( root ? root : v_Block.front() ) );
}

/*--------------------------------------------------------------------------*/

CDASolver * InvestmentFunction::get_inner_solver( void ) const {
 if( v_Block.empty() || ( ! v_Block.front() ) ||
     v_Block.front()->get_registered_solvers().empty() )
  return( nullptr );
 return( dynamic_cast< CDASolver * >
         ( v_Block.front()->get_registered_solvers().front() ) );
}

/*--------------------------------------------------------------------------*/

void InvestmentFunction::set_pieces( void ) {
 v_pieces.clear();

 // the inner Block is made of the Blocks of the class of the methods of the
 // assets, each with its own copy of the assets, and an inner Block that is
 // not is its own piece, which resolve_asset_methods() refuses
 if( ( v_Block.size() == 1 ) && v_Block.front() ) {
  const auto inner = v_Block.front();
  std::vector< Block * > pieces;
  if( ! find_pieces( inner , asset_class() , pieces , true ) )
   pieces.assign( 1 , inner );
  for( const auto piece : pieces )
   v_pieces.emplace_back( piece , inner );
  }

 set_asset_names();
}

/*--------------------------------------------------------------------------*/

std::string InvestmentFunction::class_of(
                               const std::vector< std::string > & setters ) {
 if( setters.empty() || setters.front().empty() )
  return( "UCBlock" );
 return( setters.front().substr( 0 , setters.front().find( "::" ) ) );
}

/*--------------------------------------------------------------------------*/

std::string InvestmentFunction::asset_class( const netCDF::NcGroup & group ) {
 Index num_assets = 0;
 std::vector< std::string > setters;
 if( deserialize_dim( group , "NumAssets" , num_assets ) )
  ::deserialize( group , "AssetSetter" , num_assets , setters , true );
 return( class_of( setters ) );
}

/*--------------------------------------------------------------------------*/

bool InvestmentFunction::find_pieces( Block * root , const std::string & cls ,
                                      std::vector< Block * > & pieces ,
                                      bool through_functions )
{
 if( root->classname() == cls ) {
  pieces.push_back( root );
  return( true );
  }

 // the sub-Blocks, and the Function of the Objective if it is a Block and
 // the pieces are looked for through it
 auto sub = root->get_nested_Blocks();
 if( through_functions )
  if( auto objective = dynamic_cast< FRealObjective * >(
                                                    root->get_objective() ) )
   if( auto function = dynamic_cast< Block * >( objective->get_function() ) )
    sub.push_back( function );
 const auto size = pieces.size();
 for( const auto block : sub )
  if( ! find_pieces( block , cls , pieces , through_functions ) ) {
   pieces.resize( size );
   return( false );
   }

 return( ! sub.empty() );
}

/*--------------------------------------------------------------------------*/

void InvestmentFunction::set_asset_names( void ) {

 // names worked out for another inner Block are worked out again
 if( f_derived_names ) {
  v_asset_setter_name.clear();
  v_asset_linearization_name.clear();
  f_derived_names = false;
  }

 const auto num_assets = v_asset_indices.size();
 if( ( ! num_assets ) || ( ! v_asset_setter_name.empty() ) ||
     v_Block.empty() || ( ! v_Block.front() ) )
  return;
 const auto piece = get_piece( 0 , 0 );
 if( ! piece )
  return;

 /* An instance that does not name the methods of its assets says only
  * their type: a unit is then resized if its class offers it, and
  * replicated otherwise. The units of a UCBlock are its first sub-Blocks.
  * A name left empty, that of a unit the piece has not, makes deserialize()
  * fail, or the first compute() after a new inner Block [see
  * resolve_asset_methods()]. */

 v_asset_setter_name.resize( num_assets );
 v_asset_linearization_name.resize( num_assets );

 for( Index i = 0 ; i < num_assets ; ++i ) {

  // a line; else a unit, or the second size of a unit, which takes the
  // names of its first, the unit being the same
  if( v_asset_type[ i ] == eLine ) {
   v_asset_setter_name[ i ] = "UCBlock::resize_line";
   v_asset_linearization_name[ i ] = "UCBlock::get_resize_line_linearization";
   continue;
   }

  if( v_asset_indices[ i ] >= piece->get_number_nested_Blocks() )
   continue;
  const auto & cls =
   piece->get_nested_Block( v_asset_indices[ i ] )->classname();

  if( Block::get_method_fs< double >( cls + "::resize" ) ) {
   v_asset_setter_name[ i ] = "UCBlock::resize_unit";
   v_asset_linearization_name[ i ] = "UCBlock::get_resize_unit_linearization";
   }
  else {
   v_asset_setter_name[ i ] = "UCBlock::replicate";
   v_asset_linearization_name[ i ] = "UCBlock::get_replicate_linearization";
   }
  }

 f_derived_names = true;
}

/*--------------------------------------------------------------------------*/

void InvestmentFunction::reset_linearization() {
 v_linearization.assign( v_x.size() , 0 );
}

/*--------------------------------------------------------------------------*/

Function::FunctionValue InvestmentFunction::compute_farkas_value( void )
{
 auto block = v_Block.front();

 FunctionValue value = 0;

 // the bounds that a ColVariable has out of its type, as the 1 of a relaxed
 // binary one, or of being fixed are no Constraint, hence their multiplier is
 // written nowhere: it is what the Constraint leave of the column, which a
 // dual direction combines to 0
 std::unordered_map< const ColVariable * , double > columns;
 // a row above the Block of a Variable takes it times the constraints
 // weight of that Block, as the copies of a unit
 auto add_to_column = [ &columns ]( const ColVariable * var , double term ,
				    const Block * row ) {
  if( var->is_unitary() || var->is_fixed() )
   columns[ var ] += term * var->get_Block()->get_constraints_weight( row );
  };

 const auto obj_sign =
   ( get_inner_block_objective_sense() == Objective::eMin ) ? -1 : 1;

 // the multiplier of a two-sided row or bound belongs to the side its sign
 // points at, which is the same rule the linearization of a UnitBlock reads
 // its duals by
 auto add = [ & ]( const auto & c ) {
  const auto dual = c.get_dual();
  if( dual == 0 )
   return;

  if constexpr( std::is_base_of_v< OneVarConstraint ,
				   std::decay_t< decltype( c ) > > )
   add_to_column( static_cast< ColVariable * >( c.get_active_var( 0 ) ) ,
		  dual ,
		  c.get_Block() );
  else if( auto lf = dynamic_cast< LinearFunction * >( c.get_function() ) )
   for( const auto & [ var , coeff ] : lf->get_v_var() )
    add_to_column( var , dual * coeff , c.get_Block() );

  const auto lhs = c.get_lhs();
  const auto rhs = c.get_rhs();

  RowConstraint::RHSValue b;
  if( lhs == rhs )
   b = lhs;
  else if( ( lhs > -Inf< RowConstraint::RHSValue >() ) &&
           ( rhs < Inf< RowConstraint::RHSValue >() ) )
   b = ( obj_sign * dual >= 0 ) ? lhs : rhs;
  else
   b = ( rhs < Inf< RowConstraint::RHSValue >() ) ? rhs : lhs;


  // an infinite side carries no information: the multiplier of a row that
  // does not constrain anything is zero, and a stray infinity here would
  // poison the whole sum
  if( ( b <= -Inf< RowConstraint::RHSValue >() ) ||
      ( b >= Inf< RowConstraint::RHSValue >() ) )
   return;

  value -= dual * b;
  };

 std::queue< Block * > Q;
 Q.push( block );
 while( ! Q.empty() ) {
  auto b = Q.front();
  Q.pop();
  for( auto * sub : b->get_nested_Blocks() )
   Q.push( sub );

  b->for_each_constraint_group( [ & add ]( const BaseGroup & group ) {
    for_each_as_any_of< FRowConstraint , BoxConstraint , LB0Constraint ,
			UB0Constraint , LBConstraint , UBConstraint ,
			NNConstraint , NPConstraint ,
			ZOConstraint >( group , add ); } );
  }

 for( const auto & [ var , left ] : columns )
  value += left * ( var->is_fixed()           ? var->get_value()
		    : ( obj_sign * left > 0 ) ? var->get_ub()
					      : var->get_lb() );

 return( value );
 }  // end( InvestmentFunction::compute_farkas_value )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::add_asset_linearization
( Index i , std::vector< double > & linearization , bool direction ,
  Block * root ) {

 const auto piece = get_piece( i , root );
 if( ! piece )
  throw( std::logic_error( "InvestmentFunction::update_linearization: the "
                           "inner Block has no piece " +
                           std::to_string( i ) ) );

 /* A kappa enters the constraints it appears in through their right-hand
  * side alone, so the set of designs that a certificate of infeasibility
  * proves infeasible is a half-space, and the certificate is a cut as it
  * stands. A number of copies instead multiplies the Variable of its
  * UnitBlock wherever the UCBlock uses them, as their weight [see
  * UnitBlock::replicate()], hence it
  * multiplies the COLUMNS of that unit: a certificate then holds only over
  * the scales on which it stays dual feasible, and that interval ends at the
  * current scale. What holds at any scale is the part of the certificate
  * on the rows above the unit, with the least that one copy can make of it
  * in place of the columns: the coefficient is that minimum, which another
  * getter gives [see resolve_asset_methods()].
  *
  * Which getter gives a cut is not known here, what it reads being unknown:
  * the instance says it [see "AssetFeasibilityCut" in serialize()], and
  * when it does not, every asset gives one. */

 std::vector< double > answer;
 std::vector< double > second_answer;

 for( const auto & group : v_asset_groups ) {

  if( direction && ( ! group.feasibility_cut ) )
   throw( std::logic_error( "InvestmentFunction::add_asset_linearization: the "
                            "coefficient of asset " +
                            std::to_string( group.assets.front() ) +
                            ", read by '" + group.linearization_name +
                            "', cannot be read out of an unbounded dual "
                            "direction." ) );

  answer.resize( group.indices.size() );
  if( group.pair_linearization ) {
   // the two sizes of each unit, the second to the asset of type 2
   second_answer.resize( group.indices.size() );
   std::invoke( *group.pair_linearization , piece ,
                Block::MF_dbl_msp( answer ) ,
                Block::MF_dbl_msp( second_answer ) , group.indices ,
                group.ordered );
   }
  else
   std::invoke(
     direction ? *group.direction_linearization : *group.linearization ,
     piece ,
     Block::MF_dbl_msp( answer ) , group.indices , group.ordered );

  // a NaN is made of a dual value that the Solver of the inner Block has
  // not written [see forget_inner_duals()]: the coefficient would be made
  // of those of another evaluation, and the cut would not be one
  const auto unwritten = [ & ]( const std::vector< double > & v ) {
   return( std::any_of( v.begin() , v.end() ,
                        []( double c ) { return( std::isnan( c ) ); } ) );
   };
  if( unwritten( answer ) ||
      ( group.pair_linearization && unwritten( second_answer ) ) )
   throw( std::logic_error( "InvestmentFunction::add_asset_linearization: the "
                            "coefficient of asset " +
                            std::to_string( group.assets.front() ) +
                            ", read by '" + group.linearization_name +
                            "', is made of dual values that the Solver of "
                            "the inner Block has not written (e.g., those "
                            "of a component of a LagrangianDualSolver "
                            "solved by a Solver that gives none)" ) );

  for( Index k = 0 ; k < group.assets.size() ; ++k )
   linearization[ asset_var( group.assets[ k ] ) ] += answer[ k ];
  if( group.pair_linearization )
   for( Index k = 0 ; k < group.second_assets.size() ; ++k )
    linearization[ asset_var( group.second_assets[ k ] ) ] +=
     second_answer[ k ];
  }
} // end( InvestmentFunction::add_asset_linearization )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::update_linearization( Index i , bool direction ) {

 // Retrieve the dual solution. A dual direction is written where the dual
 // solution goes and is already in place, the caller having asked for it;
 // there is no primal solution to go with it. The Solver is that of the
 // inner Block (of the whole tree, for a TwoStageStochasticBlock), and it
 // writes the solution of all the pieces at once: it is asked for it with
 // the first piece, and the others only read it [see compute_pieces()].
 // With no asset the linearization is empty and nothing is read, so the
 // Solver need not have a dual solution (a MILP has none)

 if( v_asset_type.empty() )
  return;

 const auto solver = get_inner_solver();

 if( ( ! direction ) && ( i == 0 ) ) {
  // the whole solution: a Configuration naming the needed parts has a format
  // that depends on the :Solver of the inner Block, which is not known here
  if( solver && solver->has_dual_solution() ) {
   // what the Solver does not write stays NaN [see forget_inner_duals()]
   forget_inner_duals();
   solver->get_dual_solution( nullptr );
   }
  else
   throw( std::logic_error( "InvestmentFunction::update_linearization: "
                            "dual solution not available." ) );

  // Retrieve the primal solution.

  if( std::find( v_asset_type.begin() , v_asset_type.end() , eUnitBlock ) !=
      v_asset_type.end() ) {
   // The primal solution may only be necessary if there are UnitBlocks
   // subject to investment.
   if( solver && solver->has_var_solution() )
    solver->get_var_solution( nullptr );  // the whole of it, as above
   else
    throw( std::logic_error( "InvestmentFunction::update_linearization: "
                             "primal solution not available." ) );
  }
 }

 add_asset_linearization( i , v_linearization , direction );

}  // end( InvestmentFunction::update_linearization() )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::check_indices( const std::vector< Index > & indices ,
                                        Index n , const std::string & what ) {
 for( const auto j : indices )
  if( j >= n )
   throw( std::logic_error( what + " " + std::to_string( j ) +
                            " is out of range (there are " +
                            std::to_string( n ) + " active variables)" ) );
}  // end( InvestmentFunction::check_indices )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::resolve_asset_methods( void ) {

 if( f_methods_resolved )
  return;

 const auto num_assets = v_asset_indices.size();

 for( Index i = 0 ; i < num_assets ; ++i )
  if( ( v_asset_type[ i ] != eUnitBlock ) && ( v_asset_type[ i ] != eLine ) &&
      ( v_asset_type[ i ] != eSecondSize ) )
   throw( std::logic_error( "InvestmentFunction::resolve_asset_methods: "
                            "invalid type of asset " + std::to_string( i ) +
                            ": " + std::to_string( v_asset_type[ i ] ) ) );

 // the asset of type 0 on the unit of the asset j, or Inf< Index >()
 std::unordered_map< Index , Index > first_size;
 for( Index i = 0 ; i < num_assets ; ++i )
  if( v_asset_type[ i ] == eUnitBlock )
   first_size.emplace( v_asset_indices[ i ] , i );
 const auto first_size_of = [ & ]( Index j ) {
  const auto it = first_size.find( v_asset_indices[ j ] );
  return( it == first_size.end() ? Inf< Index >() : it->second );
  };

 // the pairs: the second size of a unit (type 2) and its first (type 0)

 std::vector< Index > second( num_assets , Inf< Index >() );
 for( Index j = 0 ; j < num_assets ; ++j )
  if( v_asset_type[ j ] == eSecondSize ) {
   const auto i = first_size_of( j );
   if( i == Inf< Index >() )
    throw( std::logic_error( "InvestmentFunction::resolve_asset_methods: "
                             "asset " + std::to_string( j ) + " is the "
                             "second size of unit " +
                             std::to_string( v_asset_indices[ j ] ) + ", "
                             "which has no asset of type 0" ) );
   second[ i ] = j;
   }

 // the names of the two methods of each asset, and whether its getter gives
 // a feasibility cut: those of the instance, or worked out of the classes of
 // the units when the inner Block was set [see set_asset_names()]

 for( Index i = 0 ; i < num_assets ; ++i )
  if( ( i >= v_asset_setter_name.size() ) || v_asset_setter_name[ i ].empty() )
   throw( std::logic_error( "InvestmentFunction::resolve_asset_methods: "
                            "asset " + std::to_string( i ) + " names no "
                            "method, and none could be worked out of the "
                            "class of its unit in the inner Block" ) );

 // the two assets of a pair name the same methods

 for( Index j = 0 ; j < num_assets ; ++j )
  if( v_asset_type[ j ] == eSecondSize ) {
   const auto i = first_size_of( j );
   const bool cut_i = v_asset_feasibility_cut.empty() ||
                      v_asset_feasibility_cut[ i ];
   const bool cut_j = v_asset_feasibility_cut.empty() ||
                      v_asset_feasibility_cut[ j ];
   if( ( v_asset_setter_name[ j ] != v_asset_setter_name[ i ] ) ||
       ( v_asset_linearization_name[ j ] != v_asset_linearization_name[ i ] )
       || ( cut_j != cut_i ) )
    throw( std::logic_error( "InvestmentFunction::resolve_asset_methods: "
                             "assets " + std::to_string( i ) + " and " +
                             std::to_string( j ) + " are the two sizes of "
                             "unit " + std::to_string( v_asset_indices[ i ] )
                             + ", and name different methods" ) );
   }

 // the assets naming the same methods go together, and are written and read
 // back with one call each [see update_blocks()]; a pair, by its asset of
 // type 0, goes with the pairs naming the same methods

 v_asset_groups.clear();

 // on an unbounded dual direction the copies of a unit are read by a getter
 // of their own, without which they give no feasibility cut
 const auto copies_cut =
   Block::get_query_fs< Block::MF_dbl_msp , Block::c_Subset & , bool >(
     "UCBlock::get_replicate_feasibility_cut" );

 for( Index i = 0 ; i < num_assets ; ++i ) {

  if( v_asset_type[ i ] == eSecondSize )
   continue;  // it goes with its first

  const bool copies = ( v_asset_linearization_name[ i ] ==
			"UCBlock::get_replicate_linearization" );
  const bool cut =
    ( v_asset_feasibility_cut.empty() || v_asset_feasibility_cut[ i ] ) &&
    ( copies_cut || ( ! copies ) );
  const bool pair = ( second[ i ] != Inf< Index >() );

  auto group = std::find_if( v_asset_groups.begin() , v_asset_groups.end() ,
                             [ & ]( const AssetGroup & g ) {
                              return( ( g.setter_name ==
                                        v_asset_setter_name[ i ] ) &&
                                      ( g.linearization_name ==
                                        v_asset_linearization_name[ i ] ) &&
                                      ( g.feasibility_cut == cut ) &&
                                      ( ( g.pair_setter != nullptr ) ==
                                        pair ) );
                              } );

  if( group == v_asset_groups.end() ) {

   AssetGroup g;
   g.setter_name = v_asset_setter_name[ i ];
   g.linearization_name = v_asset_linearization_name[ i ];
   g.feasibility_cut = cut;

   // throws for a method of the asset, or pair, that the methods factory
   // does not have in the form it is called with
   const auto throw_missing = [ & ]( const char * verb ,
                                     const std::string & name ,
                                     const char * form ) {
    throw( std::logic_error( "InvestmentFunction::resolve_asset_methods: " +
                             ( pair ? "assets " + std::to_string( i ) +
                                      " and " + std::to_string( second[ i ] )
                                      + " are " :
                                      "asset " + std::to_string( i ) +
                                      " is " ) + verb + " by '" + name +
                             "', which the methods factory does not have as "
                             "a " + form + "." ) );
    };

   if( pair ) {
    g.pair_setter = Block::get_method_fs< Block::MF_dbl_sp , Block::MF_dbl_sp ,
                                          Block::Subset && , bool >
                     ( g.setter_name );
    if( ! g.pair_setter )
     throw_missing( "written" , g.setter_name ,
                    "setter taking two spans and a Subset" );

    g.pair_linearization = Block::get_query_fs< Block::MF_dbl_msp ,
                                                Block::MF_dbl_msp ,
                                                Block::c_Subset & , bool >
                            ( g.linearization_name );
    if( ! g.pair_linearization )
     throw_missing( "read" , g.linearization_name ,
                    "getter taking two spans and a Subset" );
    }
   else {
    g.setter = Block::get_method_fs< Block::MF_dbl_sp , Block::Subset && ,
                                     bool >( g.setter_name );
    if( ! g.setter )
     throw_missing( "written" , g.setter_name ,
                    "setter taking a span and a Subset" );

    g.linearization = Block::get_query_fs< Block::MF_dbl_msp ,
                                           Block::c_Subset & , bool >
                       ( g.linearization_name );
    if( ! g.linearization )
     throw_missing( "read" , g.linearization_name , "getter taking a Subset" );
    g.direction_linearization = copies ? copies_cut : g.linearization;
    }

   v_asset_groups.push_back( std::move( g ) );
   group = std::prev( v_asset_groups.end() );
   }

  group->assets.push_back( i );
  if( pair )
   group->second_assets.push_back( second[ i ] );
  group->indices.push_back( v_asset_indices[ i ] );
  }

 for( auto & g : v_asset_groups )
  g.ordered = std::is_sorted( g.indices.begin() , g.indices.end() );

 // a name is that of a method of a class, "<class>::<method>", which the
 // methods factory calls on any Block it is given as if it were of that
 // class: it is called only on the pieces of that class [see get_piece()]
 for( const auto & g : v_asset_groups )
  for( const auto & name : { g.setter_name , g.linearization_name } ) {
   const auto cls = name.substr( 0 , name.find( "::" ) );
   for( Index i = 0 ; i < get_number_investment_sub_blocks() ; ++i )
    if( const auto piece = get_piece( i ) ;
        piece && ( piece->classname() != cls ) )
     throw( std::logic_error( "InvestmentFunction::resolve_asset_methods: '"
                              + name + "' is a method of " + cls + ", and "
                              "piece " + std::to_string( i ) + " of the "
                              "inner Block is a " + piece->classname() ) );
   }

 // a piece in design mode decides the investment itself, with design
 // Variable of its own paid in its Objective, and it is refused: the class
 // tells it with a getter "<class>::has_design" writing 1 or 0, and a class
 // that has no such name has no design mode
 for( Index i = 0 ; i < get_number_investment_sub_blocks() ; ++i ) {
  const auto piece = get_piece( i );
  if( ! piece )
   continue;
  const auto has_design = Block::get_query_fs< double & >(
                                      piece->classname() + "::has_design" );
  double design = 0;
  if( has_design )
   std::invoke( * has_design , piece , design );
  if( design )
   throw( std::logic_error( "InvestmentFunction::resolve_asset_methods: "
                            "piece " + std::to_string( i ) + " of the inner "
                            "Block is in design mode: convert the file with "
                            "design_converter first" ) );
  }

 f_methods_resolved = true;

} // end( InvestmentFunction::resolve_asset_methods )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::update_blocks() {

 // the Modification issued while writing the investment are this Function's
 // own: they are ignored up to the end, whichever way the end comes
 FlagGuard ignore_modifications( f_ignore_modifications , true );

 // the names are resolved once, the first time the investment is written
 resolve_asset_methods();

 // the investment in the assets of each group, in the order of the group,
 // and in a group of pairs that in their second sizes
 std::vector< std::vector< double > > investment( v_asset_groups.size() );
 std::vector< std::vector< double > > second_investment(
                                                     v_asset_groups.size() );
 for( Index g = 0 ; g < v_asset_groups.size() ; ++g ) {
  investment[ g ].reserve( v_asset_groups[ g ].assets.size() );
  for( const auto asset : v_asset_groups[ g ].assets )
   investment[ g ].push_back( get_var_value( asset_var( asset ) ) );
  for( const auto asset : v_asset_groups[ g ].second_assets )
   second_investment[ g ].push_back( get_var_value( asset_var( asset ) ) );
  }

 for( Index i = 0 ; i < get_number_investment_sub_blocks() ; ++i ) {

  const auto piece = get_piece( i );
  if( ! piece )
   throw( std::logic_error( "InvestmentFunction::update_blocks: the inner "
                            "Block has no piece " + std::to_string( i ) ) );

  for( Index g = 0 ; g < v_asset_groups.size() ; ++g ) {
   const auto & group = v_asset_groups[ g ];
   try {
    if( group.pair_setter )
     std::invoke( *group.pair_setter , piece ,
                  Block::MF_dbl_sp( investment[ g ] ) ,
                  Block::MF_dbl_sp( second_investment[ g ] ) ,
                  Subset( group.indices ) , group.ordered , eNoBlck ,
                  eNoBlck );
    else
     std::invoke( *group.setter , piece ,
                  Block::MF_dbl_sp( investment[ g ] ) ,
                  Subset( group.indices ) , group.ordered , eNoBlck ,
                  eNoBlck );
    }
   catch( const std::exception & e ) {
    throw( std::logic_error( "InvestmentFunction::update_blocks: writing "
                             "asset " + std::to_string( group.assets.front() )
                             + " and the others written by '" +
                             group.setter_name + "': " + e.what() ) );
    }
   }
  }

 f_blocks_are_updated = true;
}  // end( InvestmentFunction::update_blocks )

/*--------------------------------------------------------------------------*/

Index InvestmentFunction::get_number_investment_sub_blocks( void ) const {
 return( v_pieces.size() );
}  // end( InvestmentFunction::get_number_investment_sub_blocks )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::send_nuclear_modification
( const Observer::ChnlName chnl ) {
 // "nuclear modification" for Function: everything changed
 global_pool.invalidate();
 f_blocks_are_updated = false;
 f_solver_changed = true;
 // what the names of the assets resolve to may depend on the inner Block,
 // when they are worked out of the classes of its units
 v_asset_groups.clear();
 f_methods_resolved = false;
 if( f_Observer )
  f_Observer->add_Modification
   ( std::make_shared< FunctionMod >( this , FunctionMod::NaNshift ) , chnl );
}  // end( InvestmentFunction::send_nuclear_modification )


/*--------------------------------------------------------------------------*/

void InvestmentFunction::output_variable_values() const {
 if( f_output_filename.empty() )
  return;

 // a record at a time, the components of an InvestmentBlock possibly
 // appending to the same file in parallel
 std::lock_guard< std::mutex > lock( output_mutex() );
 std::ofstream file( f_output_filename , std::ios_base::app );

 if( ! file.is_open() ) {
  std::cerr << "InvestmentFunction::output_variable_values: "
            << "it was not possible to open the file \""
            << f_output_filename + "\"." << std::endl;
  return;
 }

 file << "Variables: " << v_x.size() << std::endl;
 file << std::setprecision( 20 );
 for( Index i = 0 ; i < v_x.size() ; ++i )
  file << get_var_value( i ) << std::endl;
}

/*--------------------------------------------------------------------------*/

void InvestmentFunction::output_function_value() const {
 if( f_output_filename.empty() )
  return;

 std::lock_guard< std::mutex > lock( output_mutex() );
 std::ofstream file( f_output_filename , std::ios_base::app );

 if( ! file.is_open() ) {
  std::cerr << "InvestmentFunction::output_function_value: "
            << "it was not possible to open the file \""
            << f_output_filename + "\"." << std::endl;
  return;
 }

 file << "Function value: " << f_value << std::endl;
}

/*--------------------------------------------------------------------------*/

void InvestmentFunction::report( const std::string & message ) {
 std::lock_guard< std::mutex > lock( output_mutex() );
 std::cout << message << std::endl;
 }

/*--------------------------------------------------------------------------*/

InvestmentFunction::FunctionValue InvestmentFunction::inner_linear_term(
							     void ) const {
 FunctionValue l = 0;
 std::vector< double > unused( v_x.size() , 0 );
 add_linear_term( l , unused );
 return( l );
 }

/*--------------------------------------------------------------------------*/

void InvestmentFunction::add_scaled_parameters( void ) {
 // the accuracy and the cutoffs, in the units of the value w ( v + l ), for
 // the Solver, which sees neither w nor l, as in LagBFunction
 const auto w = v_Block.front()->get_objective_weight();
 if( ! ( w > 0 ) )
  return;
 const auto l = inner_linear_term();
 if( ! std::isnan( f_abs_acc ) )
  add_par( "dblAbsAcc" , f_abs_acc / w );
 if( ! std::isnan( f_up_cut ) )
  add_par( "dblUpCutOff" , f_up_cut / w - l );
 if( ! std::isnan( f_lw_cut ) )
  add_par( "dblLwCutOff" , f_lw_cut / w - l );
 }

/*--------------------------------------------------------------------------*/

void InvestmentFunction::set_value_estimate( double lo , double up ) {
 // in the units of the Solver, as the cutoffs [see add_scaled_parameters()];
 // with no Solver, or a weight not positive, the estimate is dropped
 const auto solver = get_inner_solver();
 if( ! solver )
  return;
 const auto w = v_Block.front()->get_objective_weight();
 if( ! ( w > 0 ) )
  return;
 const auto l = inner_linear_term();
 const auto to_inner = [ w , l ]( double c ) {
  return( std::isfinite( c ) ? c / w - l : c );
  };
 solver->set_value_estimate( to_inner( lo ) , to_inner( up ) );
 }

/*--------------------------------------------------------------------------*/

void InvestmentFunction::push_parameters( CDASolver * solver ) {
 add_scaled_parameters();

 // a new Solver gets them all, the same one only what has changed: f_CC is
 // differential, so that what it does not have is left as it is
 if( f_CC_changed || ( solver != f_last_solver ) ) {
  if( ! f_CC.empty() )
   solver->set_ComputeConfig( & f_CC );
  f_CC_changed = false;
  }
 }

/*--------------------------------------------------------------------------*/

void InvestmentFunction::forget_inner_duals( void ) {
 auto forget = []( auto & c ) {
  if( ! c.is_relaxed() )
   c.set_dual( NaN );
  };

 std::queue< Block * > Q;
 Q.push( v_Block.front() );
 while( ! Q.empty() ) {
  auto b = Q.front();
  Q.pop();
  for( auto * sub : b->get_nested_Blocks() )
   Q.push( sub );

  b->for_each_constraint_group( [ & forget ]( const BaseGroup & group ) {
    for_each_as_any_of< FRowConstraint , BoxConstraint , LB0Constraint ,
                        UB0Constraint , LBConstraint , UBConstraint ,
                        NNConstraint , NPConstraint ,
                        ZOConstraint >( group , forget ); } );
  }
 }

/*--------------------------------------------------------------------------*/

void InvestmentFunction::set_phase_one( C05Function * f1 ) {
 if( f1 ) {
  if( f1->get_num_active_var() != get_num_active_var() )
   throw( std::invalid_argument( "InvestmentFunction::set_phase_one: the "
                                 "phase one has not the same active "
                                 "Variable" ) );
  for( Index i = 0 ; i < get_num_active_var() ; ++i )
   if( f1->get_active_var( i ) != get_active_var( i ) )
    throw( std::invalid_argument( "InvestmentFunction::set_phase_one: the "
                                  "active Variable " + std::to_string( i ) +
                                  " of the phase one is another one" ) );
  }

 f_phase_one = f1;
 }

/*--------------------------------------------------------------------------*/

void InvestmentFunction::phase_one_cut( void ) {
 if( ( ! f_phase_one ) || ( ! f_compute_linearization ) )
  return;

 const int status = f_phase_one->compute();
 if( ( status != kOK ) && ( status != Solver::kLowPrecision ) )
  return;
 if( ! ( f_phase_one->has_linearization( true ) ||
         f_phase_one->compute_new_linearization( true ) ) )
  return;

 const Index nx = v_x.size();
 std::vector< FunctionValue > g( nx );
 f_phase_one->get_linearization_coefficients( g.data() , Range( 0 , nx ) );

 // the linearization at the current point, which only a point where the
 // inner Block is infeasible makes positive
 FunctionValue violation = f_phase_one->get_linearization_constant();
 for( Index i = 0 ; i < nx ; ++i )
  violation += g[ i ] * get_var_value( i );
 if( ! ( violation > 0 ) )
  return;

 // the cut alpha + g x <= 0 is read as the one of the certificate [see
 // get_linearization_constant()]
 v_linearization = std::move( g );
 f_farkas_value = violation;
 f_has_farkas_linearization = true;
 }

/*--------------------------------------------------------------------------*/
/*----------------------------- GlobalPool ---------------------------------*/
/*--------------------------------------------------------------------------*/

void InvestmentFunction::GlobalPool::resize( Index size ) {
 linearization_coefficients.resize( size , {} );
 linearization_constants.resize( size , NaN );
 is_diagonal.resize( size );
}  // end( InvestmentFunction::GlobalPool::resize )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::GlobalPool::store
( FunctionValue constant , std::vector< FunctionValue > coefficients ,
  Index name , bool diagonal_linearization ) {
 if( name >= size() )
  throw( std::invalid_argument( "InvestmentFunction::GlobalPool::store: "
                                "invalid linearization name." ) );
 linearization_coefficients[ name ] = coefficients;
 linearization_constants[ name ] = constant;
 is_diagonal[ name ] = diagonal_linearization;
}  // end( InvestmentFunction::GlobalPool::store )

/*--------------------------------------------------------------------------*/

bool InvestmentFunction::GlobalPool::is_linearization_there( Index name )
 const {

 if( name >= size() || std::isnan( linearization_constants[ name ] ) )
  return( false );
 return( true );
}  // end( InvestmentFunction::GlobalPool::is_linearization_there )

/*--------------------------------------------------------------------------*/

bool InvestmentFunction::GlobalPool::is_linearization_vertical( Index name )
 const {

 if( name >= size() || std::isnan( linearization_constants[ name ] ) )
  return( false );
 return( ! is_diagonal[ name ] );
}  // end( InvestmentFunction::GlobalPool::is_linearization_vertical )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::GlobalPool::store_combination_of_linearizations
( c_LinearCombination & linear_combination , Index name ,
  FunctionValue AAccMlt ) {

 if( name >= size() )
  throw( std::invalid_argument
         ( "InvestmentFunction::GlobalPool::store_combination_of_"
           "linearizations: invalid global pool name." ) );

 if( linear_combination.empty() )
  throw( std::invalid_argument
         ( "InvestmentFunction::GlobalPool::store_combination_of_"
           "linearizations: linear combination is empty." ) );

 const auto combine = []( std::vector< FunctionValue > & x ,
                          const std::vector< FunctionValue > & y ,
                          const FunctionValue multiplier ) {
  assert( x.size() == y.size() );
  for( Index i = 0 ; i < x.size() ; ++i )
   x[ i ] += multiplier * y[ i ];
 };

 bool diagonal_linearization = false;
 std::vector< FunctionValue > coefficients;
 FunctionValue constant = 0;
 FunctionValue coeff_sum_diagonal = 0;

 for( const auto name_coeff : linear_combination ) {
  const auto linearization_name = name_coeff.first;
  const auto coeff = name_coeff.second;

  if( coeff < - AAccMlt ) {
   throw( std::invalid_argument
          ( "InvestmentFunction::GlobalPool::store_combination_of_"
            "linearizations: invalid coefficient for linearization "
            "with name " +
            std::to_string( linearization_name ) + ": " +
            std::to_string( coeff ) ) );
  }

  if( ! is_linearization_there( linearization_name ) )
   throw( std::invalid_argument
          ( "InvestmentFunction::GlobalPool::store_combination_of_"
            "linearizations: there is no linearization with name " +
            std::to_string( linearization_name ) ) );

  if( coefficients.empty() )
   coefficients.resize
    ( linearization_coefficients[ linearization_name ].size() , 0 );
  combine( coefficients , linearization_coefficients[ linearization_name ] ,
           coeff );

  constant += coeff * linearization_constants[ linearization_name ];

  if( is_diagonal[ linearization_name ] ) {
   coeff_sum_diagonal += coeff;
   diagonal_linearization = true;
  }
 }

 if( diagonal_linearization &&
     std::abs( FunctionValue( 1 ) - coeff_sum_diagonal ) >
     AAccMlt * linear_combination.size() ) {

  throw( std::invalid_argument
         ( "InvestmentFunction::GlobalPool::store_combination_of_"
           "linearizations: a non-convex combination of diagonal "
           "linearizations has been provided." ) );
 }

 this->store( constant , coefficients , name , diagonal_linearization );

} // end( InvestmentFunction::GlobalPool::store_combination_of_linearizations )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::GlobalPool::delete_linearization( const Index name ) {
 if( name >= size() )
  throw( std::invalid_argument( "GlobalPool::delete_linearization: invalid "
                                "linearization name: " +
                                std::to_string( name ) ) );

 linearization_constants[ name ] = NaN;
 linearization_coefficients[ name ] = {};
}  // end( InvestmentFunction::GlobalPool::delete_linearization )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::GlobalPool::remove_variables( const Subset & removed ,
                                                       Index num_active ) {
 for( auto & coefficients : linearization_coefficients )
  if( coefficients.size() == num_active )
   compact( coefficients , removed );
}  // end( InvestmentFunction::GlobalPool::remove_variables )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::GlobalPool::delete_linearizations( Subset & which ,
                                                            bool ordered ) {
 if( which.empty() ) {  // delete them all
  for( Index i = 0 ; i < size() ; ++i )
   if( is_linearization_there( i ) )
    delete_linearization( i );
 }
 else {                 // delete the given subset
  if( ! ordered )
   std::sort( which.begin() , which.end() );

  if( which.back() >= size() )
   throw( std::invalid_argument( "InvestmentFunction::GlobalPool::delete_linea"
                                 "rizations: invalid linearization name." ) );

  for( auto i : which )
   if( is_linearization_there( i ) )
    delete_linearization( i );
 }
}

/*--------------------------------------------------------------------------*/

void InvestmentFunction::GlobalPool::deserialize
( const netCDF::NcGroup & group ) {

 auto gs = group.getDim( "InvestmentFunction_MaxGlob" );
 const auto global_pool_size = gs.isNull() ? 0 : gs.getSize();

 linearization_constants.assign( global_pool_size , NaN );
 linearization_coefficients.resize( global_pool_size , {} );
 is_diagonal.assign( global_pool_size , true );

 if( global_pool_size ) {

  ::deserialize( group , "InvestmentFunction_Constants" , global_pool_size ,
                 linearization_constants , false , false );

  auto nct = group.getVar( "InvestmentFunction_Type" );
  if( nct.isNull() )
   throw( std::logic_error( "InvestmentFunction::GlobalPool::deserialize: "
                            "InvestmentFunction_Type was not found." ) );

  auto nc_coeff = group.getVar( "InvestmentFunction_Coefficients" );

  // Number of non-NaN constants
  auto num_constants = std::count_if( std::cbegin( linearization_constants ) ,
                                      std::cend( linearization_constants ) ,
                                      []( FunctionValue v ) {
                                       return( ! std::isnan( v ) ); } );

  Index num_var = 0;

  if( num_constants ) {
   // At least one linearization constant is not NaN. In this case, the
   // coefficients must be provided.
   if( nc_coeff.isNull() )
    throw( std::logic_error( "InvestmentFunction::GlobalPool::deserialize: "
                             "InvestmentFunction_Coefficients was not found."
                             ) );

   // Retrieve the number of variables.

   assert( nc_coeff.getDimCount() == 1 );
   const auto dim_size = nc_coeff.getDim( 0 ).getSize();
   if( dim_size % num_constants != 0 )
    throw( std::logic_error( "InvestmentFunction::GlobalPool::deserialize: "
                             "InvestmentFunction_Coefficients has an "
                             "incompatible dimension." ) );

   num_var = dim_size / num_constants;
  }

  Index coeff_start = 0;

  for( Index i = 0 ; i < global_pool_size ; ++i ) {
   int type;
   nct.getVar( { i } , &type );
   is_diagonal[ i ] = ( type != 0 );

   if( ! std::isnan( linearization_constants[ i ] ) ) {
    // There is a linearization that is not
    linearization_coefficients[ i ].resize( num_var );
    nc_coeff.getVar( { coeff_start } , { num_var } ,
                     linearization_coefficients[ i ].data() );
    coeff_start += num_var;
   }
  }
 }

 auto nic = group.getDim( "InvestmentFunction_ImpCoeffNum" );
 if( ( ! nic.isNull() ) && ( nic.getSize() ) ) {
  important_linearization_lin_comb.resize( nic.getSize() );

  auto ncCI = group.getVar( "InvestmentFunction_ImpCoeffInd" );
  if( ncCI.isNull() )
   throw( std::logic_error( "InvestmentFunction::GlobalPool::deserialize: "
                            "InvestmentFunction_ImpCoeffInd was not "
                            "found." ) );

  auto ncCV = group.getVar( "InvestmentFunction_ImpCoeffVal" );
  if( ncCV.isNull() )
   throw( std::logic_error( "InvestmentFunction::GlobalPool::deserialize: "
                            "InvestmentFunction_ImpCoeffVal was not "
                            "found." ) );

  for( Index i = 0 ; i < important_linearization_lin_comb.size() ; ++i ) {
   ncCI.getVar( { i } , &( important_linearization_lin_comb[ i ].first ) );
   ncCV.getVar( { i } , &( important_linearization_lin_comb[ i ].second ) );
  }
 }
 else
  important_linearization_lin_comb.clear();

}  // end( InvestmentFunction::GlobalPool::deserialize )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::GlobalPool::serialize( netCDF::NcGroup & group )
 const {

 const auto global_pool_size = size();

 if( global_pool_size ) {

  auto size_dim = group.addDim( "InvestmentFunction_MaxGlob" ,
                                global_pool_size );

  group.addVar( "InvestmentFunction_Constants" , netCDF::NcDouble() ,
                size_dim ).putVar( linearization_constants.data() );

  Index num_var = 0;
  Index coeff_dim_size = 0;
  for( Index i = 0 ; i < global_pool_size ; ++i )
   if( ! std::isnan( linearization_constants[ i ] ) ) {
    if( num_var == 0 )
     num_var = linearization_coefficients[ i ].size();
    assert( num_var == linearization_coefficients[ i ].size() );
    coeff_dim_size += num_var;
   }

  if( coeff_dim_size ) {
   auto nc_coeff_dim = group.addDim( "InvestmentFunction_Coefficients_Dim" ,
                                     coeff_dim_size );
   auto nc_coeff = group.addVar( "InvestmentFunction_Coefficients" ,
                                 netCDF::NcDouble() , nc_coeff_dim );
   Index coeff_start = 0;
   for( Index i = 0 ; i < global_pool_size ; ++i )
    if( ! std::isnan( linearization_constants[ i ] ) ) {
     nc_coeff.putVar( { coeff_start } , { num_var } ,
                      linearization_coefficients[ i ].data() );
     coeff_start += num_var;
    }
  }

  std::vector< int > type( global_pool_size );
  for( Index i = 0 ; i < global_pool_size ; ++i )
   type[ i ] = is_diagonal[ i ] ? 1 : 0;

  group.addVar( "InvestmentFunction_Type" , netCDF::NcByte() , size_dim )
   .putVar( { 0 } , { global_pool_size } , type.data() );
 }

 if( ! important_linearization_lin_comb.empty() ) {
  auto linearization_dim = group.addDim
   ( "InvestmentFunction_ImpCoeffNum" ,
     important_linearization_lin_comb.size() );

  auto linearization_coeff_index = group.addVar
   ( "InvestmentFunction_ImpCoeffInd" , netCDF::NcInt() , linearization_dim );

  auto linearization_coeff_value = group.addVar
   ( "InvestmentFunction_ImpCoeffVal" , netCDF::NcDouble() ,
     linearization_dim );

  for( Index i = 0 ; i < important_linearization_lin_comb.size() ; ++i ) {
   linearization_coeff_index.putVar
    ( { i } , important_linearization_lin_comb[ i ].first );
   linearization_coeff_value.putVar
    ( { i } , important_linearization_lin_comb[ i ].second );
  }
 }
}  // end( InvestmentFunction::GlobalPool::serialize )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::GlobalPool::clone( const GlobalPool & global_pool ) {

 if( this->size() < global_pool.size() ) {
  // resize this GlobalPool to accomodate the given elements
  this->resize( global_pool.size() );
 }

 std::copy( global_pool.is_diagonal.cbegin() ,
            global_pool.is_diagonal.cend() ,
            is_diagonal.begin() );

 std::copy( global_pool.linearization_constants.cbegin() ,
            global_pool.linearization_constants.cend() ,
            linearization_constants.begin() );

 // the places past those of the given GlobalPool hold no linearization
 std::fill( linearization_constants.begin() + global_pool.size() ,
            linearization_constants.end() , NaN );

 important_linearization_lin_comb =
  global_pool.important_linearization_lin_comb;

 for( Index i = 0 ; i < global_pool.size() ; ++i )
  linearization_coefficients[ i ] =
                               global_pool.linearization_coefficients[ i ];
}  // end( InvestmentFunction::GlobalPool::clone )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::GlobalPool::clone( GlobalPool && global_pool ) {

 // The size of the GlobalPool will be at least the size it currently has.
 const auto size = std::max( this->size() , global_pool.size() );

 is_diagonal = std::move( global_pool.is_diagonal );

 linearization_constants = std::move( global_pool.linearization_constants );

 important_linearization_lin_comb =
  std::move( global_pool.important_linearization_lin_comb );

 linearization_coefficients =
  std::move( global_pool.linearization_coefficients );

 // Possibly resize this GlobalPool so that it has at least the same size it
 // had before.

 this->resize( size );

}  // end( InvestmentFunction::GlobalPool::clone )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::GlobalPool::get_linearization_coefficients
( FunctionValue * g , Range range , Index name ) const {
 if( ! is_linearization_there( name ) )
  throw( std::invalid_argument( "InvestmentFunction::GlobalPool::get_"
                                "linearization_coefficients: there is no "
                                "linearization with name " +
                                std::to_string( name ) ) );
 for( Index i = range.first ; i < range.second ; ++i )
  g[ i - range.first ] = linearization_coefficients[ name ][ i ];
}  // end( InvestmentFunction::GlobalPool::get_linearization_coefficients )

/*--------------------------------------------------------------------------*/

void InvestmentFunction::GlobalPool::get_linearization_coefficients
( FunctionValue * g , c_Subset & subset , const bool ordered , Index name )
 const {
 if( ! is_linearization_there( name ) )
  throw( std::invalid_argument( "InvestmentFunction::GlobalPool::get_"
                                "linearization_coefficients: there is no "
                                "linearization with name " +
                                std::to_string( name ) ) );
 Index k = 0;
 for( auto i : subset )
  g[ k++ ] = linearization_coefficients[ name ][ i ];
}  // end( InvestmentFunction::GlobalPool::get_linearization_coefficients )

/*--------------------------------------------------------------------------*/
/*------------------------ InvestmentFunctionState -------------------------*/
/*--------------------------------------------------------------------------*/

void InvestmentFunctionState::deserialize( const netCDF::NcGroup & group ) {
 global_pool.deserialize( group );
}

/*--------------------------------------------------------------------------*/

void InvestmentFunctionState::serialize( netCDF::NcGroup & group ) const {
 State::serialize( group );
 global_pool.serialize( group );
}

/*--------------------------------------------------------------------------*/

InvestmentFunctionState::InvestmentFunctionState
( const InvestmentFunction * f ) {
 if( ! f )
  return;
 global_pool.clone( f->global_pool );
}

/*--------------------------------------------------------------------------*/
/*-------------------- End File InvestmentFunction.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
