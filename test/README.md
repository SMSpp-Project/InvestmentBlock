# InvestmentBlock — tests

`test.cpp` is the unit test of the module, `InvestmentBlock_unit_test`, with
the Configuration files it reads (`IBOCfg.txt`, `IFCfg.txt`, `BSCfg.txt`,
`UnitBCfg.txt`, `MILPCfg.txt`, and their `-MIP` variants, whose inner
`:MILPSolver` keeps the integer `Variable`).
The `makefile` builds the executable including the `InvestmentBlock`,
`UCBlock` and `MILPSolver` modules; without the last two, their include lines
are commented out together with the `-DHAVE_UCBLOCK` and `-DHAVE_MILPSOLVER`
of `TDEF`, and the tests that need them are left out, as in a CMake build
without these modules.
The official cross-module testers are in the
[tests repo](https://gitlab.com/smspp/tests) (`tests/InvestmentBlock/`).
