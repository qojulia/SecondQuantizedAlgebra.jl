# The ordinary suite. The static contracts in `quality/` run in the JET workflow.
using ExactCoefficients
using ParallelTestRunner: ParallelTestRunner, find_tests

testsuite = find_tests(@__DIR__)
filter!(entry -> !startswith(first(entry), "quality/"), testsuite)
ParallelTestRunner.runtests(ExactCoefficients, ARGS; testsuite)
