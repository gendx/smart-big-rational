use verus_builtin_macros::verus;
use vstd::prelude::*;

verus! {

pub open spec fn divides(d: nat, n: nat) -> bool {
    d > 0 && n % d == 0
}

pub open spec fn is_prime(n: nat) -> bool {
    n >= 2 && forall|k: nat| 1 < k < n ==> !divides(k, n)
}

} // verus!
