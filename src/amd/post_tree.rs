// SPDX-License-Identifier: Apache-2.0
use super::{EMPTY, Error, Postorder, as_i64, at, at_mut, dec, idx, inc, put, read};

/// Traverse each root of a forest with the C explicit stack.
/// # Errors
/// Rejects parent indices outside the forest and cycles.
/// An index outside a work array returns an invalid-input error.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// let (k, r) = osqp::amd::post_tree(&[1, -1])?;
/// assert_eq!(k, 2);
/// assert_eq!(r.order, [0, 1]);
/// # Ok::<(), osqp::amd::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn post_tree(parent: &[i64]) -> Result<(i64, Postorder), Error> {
    super::postorder::forest(parent)?;
    let n = parent.len();
    let mut r = Postorder {
        order: vec![EMPTY; n],
        child: vec![EMPTY; n],
        sibling: vec![EMPTY; n],
        stack: vec![0; n],
    };
    for i in (0..n).rev() {
        let p = *at(parent, i)?;
        if p != EMPTY {
            *at_mut(&mut r.sibling, i)? = read(&r.child, p)?;
            put(&mut r.child, p, as_i64(i)?)?;
        }
    }
    let mut k = 0;
    for i in 0..n {
        if *at(parent, i)? == EMPTY {
            k = raw(
                as_i64(i)?,
                k,
                &mut r.child,
                &r.sibling,
                &mut r.order,
                &mut r.stack,
            )?;
        }
    }
    Ok((k, r))
}

pub(super) fn raw(
    root: i64,
    mut k: i64,
    child: &mut [i64],
    sibling: &[i64],
    order: &mut [i64],
    stack: &mut [i64],
) -> Result<i64, Error> {
    let mut head = 0_i64;
    *at_mut(stack, 0)? = root;
    while head >= 0 {
        let i = idx(read(stack, head)?)?;
        if *at(child, i)? != EMPTY {
            let mut f = *at(child, i)?;
            while f != EMPTY {
                head = inc(head)?;
                f = read(sibling, f)?;
            }
            let mut h = head;
            f = *at(child, i)?;
            while f != EMPTY {
                put(stack, h, f)?;
                h = dec(h)?;
                f = read(sibling, f)?;
            }
            *at_mut(child, i)? = EMPTY;
        } else {
            head = dec(head)?;
            *at_mut(order, i)? = k;
            k = inc(k)?;
        }
    }
    Ok(k)
}
