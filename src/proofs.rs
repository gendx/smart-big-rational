use verus_builtin_macros::verus;
use vstd::arithmetic::div_mod::lemma_fundamental_div_mod;
use vstd::prelude::*;

#[cfg_attr(verus_keep_ghost, verus_verify)]
#[cfg_attr(verus_keep_ghost, verus_spec(ret =>
    requires
        1 <= n,
    ensures
        product_u32(ret@) == n as nat
))]
fn decompose_sieve_u32(mut n: u32) -> Vec<u32> {
    #[cfg(verus_keep_ghost)]
    proof_decl! {
        let ghost orig_n = n as nat;
    }
    let mut factors = Vec::new();
    let mut d: u32 = 2;
    #[cfg(verus_keep_ghost)]
    proof! {
        assert(product_u32(factors@) == 1);
    }
    #[cfg_attr(verus_keep_ghost, verus_spec(
        invariant
            1 <= n,
            2 <= d <= u16::MAX + 1,
            product_u32(factors@) * n as nat == orig_n,
        decreases u32::MAX - d,
    ))]
    loop {
        let Some(dd) = d.checked_mul(d) else {
            break;
        };
        #[cfg(verus_keep_ghost)]
        proof! {
            assert(d <= u16::MAX) by (nonlinear_arith)
                requires
                 d * d <= u32::MAX;
        }
        if dd > n {
            break;
        }
        #[cfg_attr(verus_keep_ghost, verus_spec(
            invariant
                1 <= n,
                2 <= d,
                product_u32(factors@) * n as nat == orig_n,
            decreases n,
        ))]
        while n % d == 0 {
            #[cfg(verus_keep_ghost)]
            proof! {
                lemma_divide_step(factors@, n as nat, d, orig_n);
            }
            factors.push(d);
            n /= d;
        }
        d += 1;
    }
    if n != 1 {
        #[cfg(verus_keep_ghost)]
        proof! {
            lemma_product_u32_push(factors@, n);
        }
        factors.push(n);
    }
    factors
}

verus! {

pub open spec fn divides(n: nat, d: nat) -> bool {
    1 <= d && n % d == 0
}

pub open spec fn product_u32(s: Seq<u32>) -> nat {
    s.fold_left(1nat, |acc: nat, d: u32| acc * d as nat)
}

pub proof fn lemma_product_u32_push(s: Seq<u32>, x: u32)
    ensures
        product_u32(s.push(x)) == product_u32(s) * x as nat,
{
    assert(s.push(x).drop_last() =~= s);
}

pub proof fn lemma_divide_step(s: Seq<u32>, n: nat, d: u32, orig_n: nat)
    requires
        1 <= n,
        2 <= d,
        divides(n, d as nat),
        product_u32(s) * n == orig_n,
    ensures
        1 <= (n / d as nat) < n,
        product_u32(s.push(d)) * (n / d as nat) == orig_n,
{
    let q = n / d as nat;
    lemma_fundamental_div_mod(n as int, d as int);

    let p = product_u32(s);
    lemma_product_u32_push(s, d);

    assert(1 <= q < n && p * d * q == orig_n) by (nonlinear_arith)
        requires
            1 <= n,
            2 <= d,
            n == d * q,
            p * n == orig_n,
    ;
}

} // verus!
