##############################################################################
################################ makefile ####################################
##############################################################################
#                                                                            #
#   makefile of test (for InvestmentBlock)                                   #
#                                                                            #
#                              Antonio Frangioni                             #
#                          Dipartimento di Informatica                       #
#                              Universita' di Pisa                           #
#                                                                            #
##############################################################################

# module name
NAME = InvestmentBlock_unit_test

# basic directory
DIR = .

# common flags
COMMON_SW = -std=c++20 $(SMSppSWERR)

# debug switches
SW_DEBUG = -g $(SMSppSWDBG) -fno-inline $(COMMON_SW)
# debug switches with address sanitizer and extra pedantic warning
SW_DEBUG_ASAN = -g3 $(SMSppSWDBG) -fno-inline $(COMMON_SW) \
	-fsanitize=undefined -fsanitize=address -fno-omit-frame-pointer \
	-Wpedantic -Wextra -Wno-unused-parameter
# production switches
SW_RELEASE = -O3 $(COMMON_SW) -DNDEBUG

# compiler
CC = clang++

# default target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

default: release

# debug target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

debug: SW = $(SW_DEBUG)
debug: $(DIR)/$(NAME)

# debug_asan target - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

debug_asan: SW = $(SW_DEBUG_ASAN)
debug_asan: $(DIR)/$(NAME)

# release target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

release: SW = $(SW_RELEASE)
release: $(DIR)/$(NAME)

# clean target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

clean::
	rm -f $(DIR)/*.o $(DIR)/*~ $(DIR)/$(NAME)

# define & include the necessary modules- - - - - - - - - - - - - - - - - - -
# if a module is not used in the current configuration, just comment out the
# corresponding include line
# each module outputs some macros to be used here:
# *OBJ is the final object(s) / library
# *LIB is the external libraries + -L< libdirs >
# *H   is the list of all include files
# *INC is the -I< include directories >

# InvestmentBlock
InvsBkSDR = ..
include $(InvsBkSDR)/makefile-c

# UCBlock, for the tests on a UCBlock inside (comment out together with the
# -DHAVE_UCBLOCK below if not required)
UCBckDIR = ../../UCBlock
include $(UCBckDIR)/lib/makefile

# MILPSolver, for the tests that solve the Block (comment out together with
# the -DHAVE_MILPSOLVER below if not required)
MILPSSDR = ../../MILPSolver
include $(MILPSSDR)/makefile-s

# the tests compiled in
TDEF = -DHAVE_UCBLOCK -DHAVE_MILPSOLVER

# main module (linking phase) - - - - - - - - - - - - - - - - - - - - - - - -

# object files
MOBJ =  $(InvsBkOBJ) $(UCBckOBJ) $(MILPSOBJ)

# libraries
MLIB =  $(InvsBkLIB) $(UCBckLIB) $(MILPSLIB)

$(DIR)/$(NAME): $(MOBJ) $(DIR)/test.o
	$(CC) -o $(DIR)/$(NAME) $(DIR)/test.o $(MOBJ) $(MLIB) $(SW)

# dependencies: every .o from its .cpp + every recursively included .h- - - -

# include directives
MINC =  $(InvsBkINC) $(UCBckINC) $(MILPSINC)

# includes
MH =    $(InvsBkH) $(UCBckH) $(MILPSH)

# compile command

$(DIR)/test.o: $(DIR)/test.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(TDEF) $(SW)

# distclean target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

distclean: clean

# phony targets - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

.PHONY: debug debug_asan release clean distclean

############################ End of makefile #################################
