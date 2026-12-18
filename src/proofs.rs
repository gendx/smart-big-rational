use verus_builtin_macros::verus;
use vstd::arithmetic::div_mod::{
    lemma_div_decreases, lemma_fundamental_div_mod, lemma_mod_multiples_basic,
};
use vstd::prelude::*;

/// Smooth decomposition into a product of small prime factors times a
/// remainder.
#[cfg_attr(verus_keep_ghost, verus_verify)]
pub struct SmoothDecomposition {
    primes: Vec<u16>,
    remainder: u32,
}

verus! {

impl SmoothDecomposition {
    #[verifier::type_invariant]
    closed spec fn invariant(&self) -> bool {
        all_prime_u16(self.primes@) && is_sorted_u16(self.primes@) && (self.remainder == 1
            || self.remainder > u16::MAX) && no_smaller_divisors(
            self.remainder as nat,
            u16::MAX as nat + 1,
        )
    }

    pub closed spec fn spec_view(&self) -> nat {
        product_u16(self.primes@) * self.remainder as nat
    }
}

impl View for SmoothDecomposition {
    type V = nat;

    open spec fn view(&self) -> nat {
        self.spec_view()
    }
}

} // verus!

#[cfg_attr(verus_keep_ghost, verus_verify, verus_spec(ret =>
    requires
        1 <= n,
    ensures
        ret@ == n as nat,
))]
fn decompose_sieve_u32(mut n: u32) -> SmoothDecomposition {
    #[cfg(verus_keep_ghost)]
    proof_decl! {
        let ghost orig_n = n as nat;
    }
    let mut factors = Vec::new();
    let mut d: u16 = 2;
    #[cfg(verus_keep_ghost)]
    proof! {
        assert(product_u16(factors@) == 1);
    }
    #[cfg_attr(verus_keep_ghost, verus_spec(
        invariant
            1 <= n,
            2 <= d <= u16::MAX,
            no_smaller_divisors(n as nat, d as nat),
            product_u16(factors@) * n as nat == orig_n,
            all_prime_u16(factors@),
            is_sorted_u16(factors@),
            last_is_smaller_u16(factors@, d),
        ensures
            n < d * d || (n > u16::MAX && no_smaller_divisors(n as nat, u16::MAX as nat + 1)),
        decreases u16::MAX - d,
    ))]
    loop {
        let d32 = d as u32;
        #[cfg(verus_keep_ghost)]
        proof! {
            assert(d32 * d32 <= u32::MAX) by (nonlinear_arith)
                requires
                    d32 <= u16::MAX;
        }
        if n < d32 * d32 {
            break;
        }
        #[cfg_attr(verus_keep_ghost, verus_spec(
            invariant
                1 <= n,
                2 <= d,
                no_smaller_divisors(n as nat, d as nat),
                product_u16(factors@) * n as nat == orig_n,
                all_prime_u16(factors@),
                is_sorted_u16(factors@),
                last_is_smaller_u16(factors@, d),
            ensures
                !divides(n as nat, d as nat),
            decreases n,
        ))]
        while n % d as u32 == 0 {
            #[cfg(verus_keep_ghost)]
            proof! {
                lemma_div_decreases(n as int, d as int);
                lemma_div_positive(n as nat, d as nat);
                lemma_quotient_has_no_smaller_divisors(n as nat, d as nat);
                lemma_product_u16_push_divisor(factors@, n as nat, d, orig_n);
                lemma_divides_without_smaller_divisors_is_prime(n as nat, d as nat);
                lemma_is_sorted_u16_push(factors@, d);
            }
            factors.push(d);
            n /= d as u32;
        }
        if d == u16::MAX {
            #[cfg(verus_keep_ghost)]
            proof! {
                if n == 1 {
                    assert(n < d * d) by (nonlinear_arith)
                        requires
                            n == 1,
                            2 <= d,
                    ;
                } else {
                    lemma_no_smaller_divisors_is_larger(n as nat, d as nat);
                    assert(n > u16::MAX);
                }
            }
            break;
        }
        d += 1;
    }
    if n != 1 && n <= u16::MAX as u32 {
        #[cfg(verus_keep_ghost)]
        proof! {
            lemma_product_u16_push(factors@, n as u16);
            lemma_sieve_remainder_is_prime(n as nat, d as nat);
            lemma_sieve_remainder_is_larger(n as nat, d as nat);
            lemma_is_sorted_u16_push(factors@, n as u16);
        }
        factors.push(n as u16);
        n = 1;
    }
    #[cfg(verus_keep_ghost)]
    proof! {
        if n == 1 {
            lemma_one_has_no_smaller_divisors(u16::MAX as nat + 1);
        } else if n < d * d {
            lemma_sieve_remainder_is_prime(n as nat, d as nat);
        }
        assert(no_smaller_divisors(n as nat, u16::MAX as nat + 1));
    }
    SmoothDecomposition {
        primes: factors,
        remainder: n,
    }
}

verus! {

pub open spec fn divides(n: nat, d: nat) -> bool {
    1 <= d && n % d == 0
}

pub open spec fn is_prime(n: nat) -> bool {
    1 < n && forall|k: nat| 1 < k < n ==> !divides(n, k)
}

pub open spec fn all_prime_u16(s: Seq<u16>) -> bool {
    s.all(|d: u16| is_prime(d as nat))
}

pub open spec fn no_smaller_divisors(n: nat, d: nat) -> bool {
    forall|k: nat| 1 < k < d ==> !divides(n, k)
}

pub open spec fn product_u16(s: Seq<u16>) -> nat {
    s.fold_left(1nat, |acc: nat, d: u16| acc * d as nat)
}

pub open spec fn is_sorted_u16(s: Seq<u16>) -> bool {
    forall|i: int, j: int| 0 <= i < j < s.len() ==> s[i] <= s[j]
}

pub open spec fn last_is_smaller_u16(s: Seq<u16>, x: u16) -> bool {
    0 < s.len() ==> s.last() <= x
}

pub proof fn lemma_product_u16_push(s: Seq<u16>, x: u16)
    ensures
        product_u16(s.push(x)) == product_u16(s) * x as nat,
{
    assert(s.push(x).drop_last() =~= s);
}

pub proof fn lemma_is_sorted_u16_push(s: Seq<u16>, x: u16)
    requires
        is_sorted_u16(s),
        last_is_smaller_u16(s, x),
    ensures
        is_sorted_u16(s.push(x)),
        last_is_smaller_u16(s.push(x), x),
{
    assert(s.push(x).drop_last() =~= s);
}

pub proof fn lemma_div_positive(n: nat, d: nat)
    requires
        1 <= n,
        divides(n, d),
    ensures
        1 <= n / d,
{
    let q = n / d;
    lemma_fundamental_div_mod(n as int, d as int);
    assert(1 <= q) by (nonlinear_arith)
        requires
            1 <= n,
            n == d * q,
    ;
}

pub proof fn lemma_divides_is_smaller(n: nat, d: nat)
    requires
        1 <= n,
        divides(n, d),
    ensures
        d <= n,
{
    let q = n / d;
    lemma_fundamental_div_mod(n as int, d as int);
    assert(d <= n) by (nonlinear_arith)
        requires
            1 <= n,
            n == d * q,
    ;
}

pub proof fn lemma_divides_is_transitive(a: nat, b: nat, c: nat)
    requires
        divides(a, b),
        divides(b, c),
    ensures
        divides(a, c),
{
    let q = a / b;
    let r = b / c;
    lemma_fundamental_div_mod(a as int, b as int);
    lemma_fundamental_div_mod(b as int, c as int);
    assert(a == q * r * c) by (nonlinear_arith)
        requires
            a == q * b,
            b == r * c,
    ;
    lemma_mod_multiples_basic((q * r) as int, c as int);
}

pub proof fn lemma_divides_without_smaller_divisors_is_prime(n: nat, d: nat)
    requires
        2 <= d,
        divides(n, d),
        no_smaller_divisors(n, d),
    ensures
        is_prime(d),
{
    assert forall|k: nat| 1 < k < d implies !divides(d, k) by {
        if divides(d, k) {
            lemma_divides_is_transitive(n, d, k);
        }
    }
}

pub proof fn lemma_quotient_has_no_smaller_divisors(n: nat, d: nat)
    requires
        1 <= n,
        divides(n, d),
        no_smaller_divisors(n, d),
    ensures
        no_smaller_divisors(n / d, d),
{
    let q = n / d;
    lemma_fundamental_div_mod(n as int, d as int);
    lemma_mod_multiples_basic(d as int, q as int);
    assert forall|k: nat| 1 < k < d implies !divides(q, k) by {
        if divides(q, k) {
            lemma_divides_is_transitive(n, q, k);
        }
    }
}

pub proof fn lemma_no_smaller_divisors_is_larger(n: nat, d: nat)
    requires
        1 < n,
        no_smaller_divisors(n, d),
    ensures
        d <= n,
{
    if n < d {
        assert(divides(n, n));
    }
}

pub proof fn lemma_one_has_no_smaller_divisors(d: nat)
    ensures
        no_smaller_divisors(1, d),
{
    assert forall|k: nat| 1 < k < d implies !divides(1, k) by {
        if divides(1, k) {
            lemma_divides_is_smaller(1, k);
        }
    };
}

pub proof fn lemma_product_u16_push_divisor(s: Seq<u16>, n: nat, d: u16, orig_n: nat)
    requires
        1 <= n,
        divides(n, d as nat),
        product_u16(s) * n == orig_n,
    ensures
        product_u16(s.push(d)) * (n / d as nat) == orig_n,
{
    let q = n / d as nat;
    lemma_fundamental_div_mod(n as int, d as int);

    let p = product_u16(s);
    lemma_product_u16_push(s, d);

    assert(p * d * q == orig_n) by (nonlinear_arith)
        requires
            orig_n == p * n,
            n == d * q,
    ;
}

pub proof fn lemma_sieve_remainder_is_prime(n: nat, d: nat)
    requires
        1 < n,
        n < d * d,
        no_smaller_divisors(n, d),
    ensures
        is_prime(n),
{
    assert forall|k: nat| 1 < k < n implies !divides(n, k) by {
        if divides(n, k) && k >= d {
            // q is another divisor of n but is smaller than d.
            let q = n / k;
            lemma_fundamental_div_mod(n as int, k as int);
            assert(1 < q < d) by (nonlinear_arith)
                requires
                    1 < k < n,
                    n < d * d,
                    d <= k,
                    n == k * q,
            ;

            lemma_mod_multiples_basic(k as int, q as int);
            assert(divides(n, q));
        }
    }
}

pub proof fn lemma_sieve_remainder_is_larger(n: nat, d: nat)
    requires
        1 < n,
        no_smaller_divisors(n, d),
    ensures
        d <= n,
{
    assert(divides(n, n));
}

} // verus!
