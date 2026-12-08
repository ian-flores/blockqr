/*
 * Switch off floating-point contraction (fusing a * b + c into one fma) for
 * one function: NO_CONTRACT_FN on the definition (gcc), NO_CONTRACT as the
 * first statement of its body (clang). Used where a sum must round exactly
 * as an unfused build of R does.
 */
#ifndef BLOCKQR_NOCONTRACT_H
#define BLOCKQR_NOCONTRACT_H

#if defined(__clang__)
# define NO_CONTRACT _Pragma("clang fp contract(off)")
#else
# define NO_CONTRACT
#endif
#if defined(__GNUC__) && !defined(__clang__)
# define NO_CONTRACT_FN __attribute__((optimize("fp-contract=off")))
#else
# define NO_CONTRACT_FN
#endif

#endif
