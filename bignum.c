/**
 * Arbitrary-precision integer arithmetic on decimal strings.
 *
 * Magnitudes are held as little-endian arrays of base 10^9 limbs, so that
 * converting to and from decimal text is linear.  Multiplication is the
 * schoolbook algorithm and division is Knuth's Algorithm D.
 *
 * \file   bignum.c
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "bignum.h"
#define BASE 1000000000u
#define BASE_DIGITS 9
/** An unsigned magnitude.  Zero is represented by n == 0. */
typedef struct {
	uint32_t *d; /**< Limbs, least significant first. */
	size_t n;    /**< Number of limbs in use, with no leading zero limb. */
} Mag;
/** A signed integer. */
typedef struct {
	Mag m;
	int neg; /**< Never set when the magnitude is zero. */
} Big;
static void magTrim(Mag *m)
{
	while (m->n && m->d[m->n - 1] == 0) m->n--;
}
/** Allocates a zeroed magnitude with room for \a cap limbs. */
static int magAlloc(Mag *m, size_t cap)
{
	m->d = calloc(cap ? cap : 1, sizeof(uint32_t));
	m->n = 0;
	return m->d != NULL;
}
static void magFree(Mag *m)
{
	free(m->d);
	m->d = NULL;
	m->n = 0;
}
static int magCmp(const Mag *a, const Mag *b)
{
	size_t i;
	if (a->n != b->n) return a->n < b->n ? -1 : 1;
	for (i = a->n; i-- > 0;)
		if (a->d[i] != b->d[i]) return a->d[i] < b->d[i] ? -1 : 1;
	return 0;
}
static int magAdd(const Mag *a, const Mag *b, Mag *r)
{
	size_t n = (a->n > b->n ? a->n : b->n) + 1;
	size_t i;
	uint32_t carry = 0;
	if (!magAlloc(r, n)) return 0;
	for (i = 0; i < n; i++) {
		uint32_t s = carry;
		if (i < a->n) s += a->d[i];
		if (i < b->n) s += b->d[i];
		carry = s >= BASE;
		r->d[i] = carry ? s - BASE : s;
	}
	r->n = n;
	magTrim(r);
	return 1;
}
/** Computes a - b, which must not be negative. */
static int magSub(const Mag *a, const Mag *b, Mag *r)
{
	size_t i;
	int borrow = 0;
	if (!magAlloc(r, a->n)) return 0;
	for (i = 0; i < a->n; i++) {
		int64_t t = (int64_t)a->d[i] - borrow - (i < b->n ? b->d[i] : 0);
		borrow = t < 0;
		if (borrow) t += BASE;
		r->d[i] = (uint32_t)t;
	}
	r->n = a->n;
	magTrim(r);
	return 1;
}
static int magMul(const Mag *a, const Mag *b, Mag *r)
{
	size_t i, j;
	if (!a->n || !b->n) return magAlloc(r, 1);
	if (!magAlloc(r, a->n + b->n)) return 0;
	for (i = 0; i < a->n; i++) {
		uint64_t carry = 0;
		for (j = 0; j < b->n; j++) {
			uint64_t t = (uint64_t)a->d[i] * b->d[j] + r->d[i + j] + carry;
			r->d[i + j] = (uint32_t)(t % BASE);
			carry = t / BASE;
		}
		r->d[i + b->n] += (uint32_t)carry;
	}
	r->n = a->n + b->n;
	magTrim(r);
	return 1;
}
/**
 * Divides \a a by \a b, which must be non-zero, storing quotient and remainder.
 */
static int magDivMod(const Mag *a, const Mag *b, Mag *q, Mag *r)
{
	size_t n = b->n;
	size_t i, j;
	if (magCmp(a, b) < 0) {
		if (!magAlloc(q, 1)) return 0;
		if (!magAlloc(r, a->n)) {
			magFree(q);
			return 0;
		}
		memcpy(r->d, a->d, a->n * sizeof(uint32_t));
		r->n = a->n;
		return 1;
	}
	if (n == 1) {
		uint64_t rem = 0;
		uint32_t div = b->d[0];
		if (!magAlloc(q, a->n)) return 0;
		if (!magAlloc(r, 1)) {
			magFree(q);
			return 0;
		}
		for (i = a->n; i-- > 0;) {
			uint64_t cur = rem * BASE + a->d[i];
			q->d[i] = (uint32_t)(cur / div);
			rem = cur % div;
		}
		q->n = a->n;
		magTrim(q);
		r->d[0] = (uint32_t)rem;
		r->n = rem ? 1 : 0;
		return 1;
	}
	{
		size_t m = a->n - n;
		uint32_t scale = (uint32_t)(BASE / ((uint64_t)b->d[n - 1] + 1));
		uint32_t *u = calloc(a->n + 1, sizeof(uint32_t));
		uint32_t *v = calloc(n, sizeof(uint32_t));
		uint64_t carry = 0;
		if (!u || !v || !magAlloc(q, m + 1)) {
			free(u);
			free(v);
			return 0;
		}
		/* Normalise so the divisor's top limb is at least BASE / 2. */
		for (i = 0; i < a->n; i++) {
			uint64_t t = (uint64_t)a->d[i] * scale + carry;
			u[i] = (uint32_t)(t % BASE);
			carry = t / BASE;
		}
		u[a->n] = (uint32_t)carry;
		carry = 0;
		for (i = 0; i < n; i++) {
			uint64_t t = (uint64_t)b->d[i] * scale + carry;
			v[i] = (uint32_t)(t % BASE);
			carry = t / BASE;
		}
		for (j = m + 1; j-- > 0;) {
			uint64_t num = (uint64_t)u[j + n] * BASE + u[j + n - 1];
			uint64_t qhat = num / v[n - 1];
			uint64_t rhat = num % v[n - 1];
			int64_t borrow = 0;
			uint64_t mc = 0;
			int64_t t;
			while (qhat >= BASE
					|| qhat * v[n - 2] > rhat * BASE + u[j + n - 2]) {
				qhat--;
				rhat += v[n - 1];
				if (rhat >= BASE) break;
			}
			for (i = 0; i < n; i++) {
				uint64_t p = qhat * v[i] + mc;
				mc = p / BASE;
				t = (int64_t)u[i + j] - borrow - (int64_t)(p % BASE);
				borrow = t < 0;
				if (borrow) t += BASE;
				u[i + j] = (uint32_t)t;
			}
			t = (int64_t)u[j + n] - borrow - (int64_t)mc;
			borrow = t < 0;
			if (borrow) t += BASE;
			u[j + n] = (uint32_t)t;
			if (borrow) {
				/* qhat was one too large; add the divisor back. */
				uint32_t c = 0;
				qhat--;
				for (i = 0; i < n; i++) {
					uint32_t s = u[i + j] + v[i] + c;
					c = s >= BASE;
					u[i + j] = c ? s - BASE : s;
				}
				u[j + n] = (u[j + n] + c) % BASE;
			}
			q->d[j] = (uint32_t)qhat;
		}
		q->n = m + 1;
		magTrim(q);
		/* The remainder is what is left in u, scaled down. */
		if (!magAlloc(r, n)) {
			magFree(q);
			free(u);
			free(v);
			return 0;
		}
		{
			uint64_t rem = 0;
			for (i = n; i-- > 0;) {
				uint64_t cur = rem * BASE + u[i];
				r->d[i] = (uint32_t)(cur / scale);
				rem = cur % scale;
			}
			r->n = n;
			magTrim(r);
		}
		free(u);
		free(v);
		return 1;
	}
}
/** Parses a decimal string into \a x. */
static BigStatus bigParse(const char *s, Big *x)
{
	size_t len, digits, i;
	const char *p;
	x->neg = 0;
	x->m.d = NULL;
	x->m.n = 0;
	if (!s) return BIG_BADNUM;
	if (*s == '-' || *s == '+') {
		x->neg = *s == '-';
		s++;
	}
	if (!*s) return BIG_BADNUM;
	for (p = s; *p; p++)
		if (*p < '0' || *p > '9') return BIG_BADNUM;
	while (*s == '0' && s[1]) s++;
	len = strlen(s);
	digits = (len + BASE_DIGITS - 1) / BASE_DIGITS;
	if (!magAlloc(&x->m, digits)) return BIG_NOMEM;
	for (i = 0; i < digits; i++) {
		size_t end = len - i * BASE_DIGITS;
		size_t start = end > BASE_DIGITS ? end - BASE_DIGITS : 0;
		uint32_t limb = 0;
		size_t k;
		for (k = start; k < end; k++) limb = limb * 10 + (uint32_t)(s[k] - '0');
		x->m.d[i] = limb;
	}
	x->m.n = digits;
	magTrim(&x->m);
	if (!x->m.n) x->neg = 0;
	return BIG_OK;
}
static char *bigFormat(const Big *x)
{
	size_t len = x->m.n ? (x->m.n - 1) * BASE_DIGITS + 10 : 1;
	char *out = malloc(len + 3);
	char *p = out;
	size_t i;
	if (!out) return NULL;
	if (x->neg) *p++ = '-';
	if (!x->m.n) {
		*p++ = '0';
	}
	else {
		p += sprintf(p, "%u", (unsigned)x->m.d[x->m.n - 1]);
		for (i = x->m.n - 1; i-- > 0;) p += sprintf(p, "%09u", (unsigned)x->m.d[i]);
	}
	*p = '\0';
	return out;
}
static void bigFree(Big *x)
{
	magFree(&x->m);
	x->neg = 0;
}
/** Takes ownership of \a m as the result \a r, with sign \a neg. */
static void bigSet(Big *r, Mag *m, int neg)
{
	r->m = *m;
	r->neg = m->n ? neg : 0;
}
static BigStatus bigAddSigned(const Big *a, const Big *b, int bneg, Big *r)
{
	Mag m;
	int ok;
	if (a->neg == bneg) {
		ok = magAdd(&a->m, &b->m, &m);
		if (!ok) return BIG_NOMEM;
		bigSet(r, &m, a->neg);
	}
	else if (magCmp(&a->m, &b->m) >= 0) {
		ok = magSub(&a->m, &b->m, &m);
		if (!ok) return BIG_NOMEM;
		bigSet(r, &m, a->neg);
	}
	else {
		ok = magSub(&b->m, &a->m, &m);
		if (!ok) return BIG_NOMEM;
		bigSet(r, &m, bneg);
	}
	return BIG_OK;
}
BigStatus bigArith(char op, const char *as, const char *bs, char **out)
{
	Big a, b, r;
	BigStatus st;
	r.m.d = NULL;
	r.m.n = 0;
	r.neg = 0;
	st = bigParse(as, &a);
	if (st != BIG_OK) return st;
	st = bigParse(bs, &b);
	if (st != BIG_OK) {
		bigFree(&a);
		return st;
	}
	switch (op) {
		case '+':
			st = bigAddSigned(&a, &b, b.neg, &r);
			break;
		case '-':
			st = bigAddSigned(&a, &b, !b.neg && b.m.n, &r);
			break;
		case '*': {
			Mag m;
			if (!magMul(&a.m, &b.m, &m)) st = BIG_NOMEM;
			else bigSet(&r, &m, a.neg != b.neg);
			break;
		}
		case '/':
		case '%': {
			Mag q, rem;
			if (!b.m.n) {
				st = BIG_DIVZERO;
				break;
			}
			if (!magDivMod(&a.m, &b.m, &q, &rem)) {
				st = BIG_NOMEM;
				break;
			}
			if (op == '/') {
				bigSet(&r, &q, a.neg != b.neg);
				magFree(&rem);
			}
			else {
				bigSet(&r, &rem, a.neg);
				magFree(&q);
			}
			break;
		}
		default:
			st = BIG_BADARG;
	}
	if (st == BIG_OK) {
		*out = bigFormat(&r);
		if (!*out) st = BIG_NOMEM;
	}
	bigFree(&a);
	bigFree(&b);
	bigFree(&r);
	return st;
}
BigStatus bigCompare(const char *as, const char *bs, int *out)
{
	Big a, b;
	BigStatus st = bigParse(as, &a);
	if (st != BIG_OK) return st;
	st = bigParse(bs, &b);
	if (st != BIG_OK) {
		bigFree(&a);
		return st;
	}
	if (a.neg != b.neg) *out = a.neg ? -1 : 1;
	else *out = a.neg ? -magCmp(&a.m, &b.m) : magCmp(&a.m, &b.m);
	bigFree(&a);
	bigFree(&b);
	return BIG_OK;
}
BigStatus bigNegate(const char *as, char **out)
{
	Big a;
	BigStatus st = bigParse(as, &a);
	if (st != BIG_OK) return st;
	a.neg = a.m.n ? !a.neg : 0;
	*out = bigFormat(&a);
	bigFree(&a);
	return *out ? BIG_OK : BIG_NOMEM;
}
BigStatus bigPow(const char *as, long long e, char **out)
{
	Big a, r;
	Mag base, result;
	int neg;
	BigStatus st;
	if (e < 0) return BIG_BADARG;
	st = bigParse(as, &a);
	if (st != BIG_OK) return st;
	neg = a.neg && (e & 1);
	base = a.m;
	if (!magAlloc(&result, 1)) {
		bigFree(&a);
		return BIG_NOMEM;
	}
	result.d[0] = 1;
	result.n = 1;
	st = BIG_OK;
	while (e) {
		Mag t;
		if (e & 1) {
			if (!magMul(&result, &base, &t)) {
				st = BIG_NOMEM;
				break;
			}
			magFree(&result);
			result = t;
		}
		e >>= 1;
		if (e) {
			if (!magMul(&base, &base, &t)) {
				st = BIG_NOMEM;
				break;
			}
			if (base.d != a.m.d) magFree(&base);
			base = t;
		}
	}
	if (st == BIG_OK) {
		bigSet(&r, &result, neg);
		*out = bigFormat(&r);
		if (!*out) st = BIG_NOMEM;
		bigFree(&r);
	}
	else {
		magFree(&result);
	}
	if (base.d != a.m.d) magFree(&base);
	bigFree(&a);
	return st;
}
const char *bigStatusMessage(BigStatus status)
{
	switch (status) {
		case BIG_OK: return "ok";
		case BIG_BADNUM: return "not a valid integer";
		case BIG_DIVZERO: return "division by zero";
		case BIG_BADARG: return "argument out of range";
		case BIG_NOMEM: return "out of memory";
	}
	return "unknown error";
}
