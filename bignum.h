/**
 * Arbitrary-precision integer arithmetic on decimal strings.
 *
 * Numbers are signed integers written as an optional '+' or '-' followed by
 * decimal digits.  Results are returned as freshly allocated strings in
 * canonical form: no leading zeros, no '+', and no "-0".
 *
 * \file   bignum.h
 */
#ifndef __BIGNUM_H__
#define __BIGNUM_H__
/**
 * The outcome of a bignum operation.
 */
typedef enum {
	BIG_OK,      /**< Success. */
	BIG_BADNUM,  /**< An operand is not a valid integer string. */
	BIG_DIVZERO, /**< Division or remainder by zero. */
	BIG_BADARG,  /**< An argument is out of range (e.g. negative exponent). */
	BIG_NOMEM    /**< Memory allocation failed. */
} BigStatus;
/**
 * Computes \a a op \a b for op one of + - * / %.  Division truncates toward
 * zero and the remainder takes the sign of the dividend, as in C.
 *
 * \param [out] out The result; the caller frees it.  Set only on success.
 */
BigStatus bigArith(char op, const char *a, const char *b, char **out);
/**
 * Compares two numbers, storing -1, 0 or 1 in \a out.
 */
BigStatus bigCompare(const char *a, const char *b, int *out);
/**
 * Raises \a a to the non-negative power \a e.
 */
BigStatus bigPow(const char *a, long long e, char **out);
/**
 * Negates \a a.
 */
BigStatus bigNegate(const char *a, char **out);
/**
 * Returns a message describing \a status.
 */
const char *bigStatusMessage(BigStatus status);
#endif /* __BIGNUM_H__ */
