use verus_builtin_macros::verus;
use vstd::arithmetic::div_mod::lemma_fundamental_div_mod;
use vstd::prelude::*;

#[cfg_attr(verus_keep_ghost, verus_verify)]
#[cfg_attr(verus_keep_ghost, verus_spec(ret =>
    requires
        1 <= n,
))]
fn decompose_sieve_u32(mut n: u32) -> Vec<u32> {
    let mut factors = Vec::new();
    let mut d: u32 = 2;
    #[cfg_attr(verus_keep_ghost, verus_spec(
        invariant
            1 <= n,
            2 <= d <= u16::MAX + 1,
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
            decreases n,
        ))]
        while n % d == 0 {
            #[cfg(verus_keep_ghost)]
            proof! {
                lemma_divide_decreases(n as nat, d as nat);
            }
            factors.push(d);
            n /= d;
        }
        d += 1;
    }
    factors
}

verus! {

pub open spec fn divides(n: nat, d: nat) -> bool {
    1 <= d && n % d == 0
}

pub proof fn lemma_divide_decreases(n: nat, d: nat)
    requires
        1 <= n,
        2 <= d,
        divides(n, d),
    ensures
        1 <= n / d < n,
{
    let q = n / d;
    lemma_fundamental_div_mod(n as int, d as int);
    assert(1 <= q < n) by (nonlinear_arith)
        requires
            1 <= n,
            2 <= d,
            n == d * q,
    ;
}

} // verus!
