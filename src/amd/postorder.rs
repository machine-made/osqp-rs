// SPDX-License-Identifier: Apache-2.0
use super::{EMPTY, Error, as_i64, at, at_mut, idx, invalid, put, read};

/// C node-to-rank map and traversal work arrays.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// assert_eq!(osqp::amd::postorder(&[-1], &[1], &[1])?.order, [0]);
/// # Ok::<(), osqp::amd::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
#[derive(Debug)]
#[non_exhaustive]
pub struct Postorder {
    /// Node-to-rank map; inactive nodes keep -1.
    pub order: Vec<i64>,
    /// Destructively consumed child lists.
    pub child: Vec<i64>,
    /// Sibling links after the largest child is moved last.
    pub sibling: Vec<i64>,
    /// Stack slots left by the traversal.
    pub stack: Vec<i64>,
}

pub(super) fn forest(parent: &[i64]) -> Result<(), Error> {
    let n = parent.len();
    if i64::try_from(n).is_err() {
        return Err(Error::Size);
    }
    for &p in parent {
        if p < EMPTY || (p != EMPTY && usize::try_from(p).map_or(true, |p| p >= n)) {
            return Err(invalid("tree parent out of range"));
        }
    }
    let mut seen = vec![0_u8; n];
    for i in 0..n {
        let mut j = as_i64(i)?;
        while j != EMPTY && *at(&seen, idx(j)?)? == 0 {
            *at_mut(&mut seen, idx(j)?)? = 1;
            j = read(parent, j)?;
        }
        if j != EMPTY && *at(&seen, idx(j)?)? == 1 {
            return Err(invalid("tree contains a cycle"));
        }
        j = as_i64(i)?;
        while j != EMPTY && *at(&seen, idx(j)?)? == 1 {
            *at_mut(&mut seen, idx(j)?)? = 2;
            j = read(parent, j)?;
        }
    }
    Ok(())
}

/// Postorder active fronts, with C's largest-child tie break.
/// # Errors
/// Rejects invalid forests, mismatched lengths, negative sizes, and active
/// children whose parents are inactive.
/// An index outside a work array returns an invalid-input error.
/// ```
/// # #[cfg(feature = "internals")]
/// # fn main() { (|| {
/// let r = osqp::amd::postorder(&[1, -1], &[1, 1], &[1, 2])?;
/// assert_eq!(r.order, [0, 1]);
/// # Ok::<(), osqp::amd::Error>(())
/// # })().unwrap(); }
/// # #[cfg(not(feature = "internals"))] fn main() {}
/// ```
pub fn postorder(parent: &[i64], nv: &[i64], fsize: &[i64]) -> Result<Postorder, Error> {
    forest(parent)?;
    let n = parent.len();
    if nv.len() != n
        || fsize.len() != n
        || nv.iter().any(|&v| v < 0)
        || fsize.iter().any(|&v| v < 0)
    {
        return Err(invalid("front array length or negative size"));
    }
    for j in 0..n {
        if *at(nv, j)? > 0 {
            let parent_j = *at(parent, j)?;
            if parent_j != EMPTY && read(nv, parent_j)? == 0 {
                return Err(invalid("active front has an inactive parent"));
            }
        }
    }
    let mut r = Postorder {
        order: vec![EMPTY; n],
        child: vec![EMPTY; n],
        sibling: vec![EMPTY; n],
        stack: vec![0; n],
    };
    raw(
        parent,
        nv,
        fsize,
        &mut r.order,
        &mut r.child,
        &mut r.sibling,
        &mut r.stack,
    )?;
    Ok(r)
}

pub(super) fn raw(
    parent: &[i64],
    nv: &[i64],
    fsize: &[i64],
    order: &mut [i64],
    child: &mut [i64],
    sibling: &mut [i64],
    stack: &mut [i64],
) -> Result<(), Error> {
    let n = parent.len();
    child.fill(EMPTY);
    sibling.fill(EMPTY);
    for j in (0..n).rev() {
        if *at(nv, j)? > 0 {
            let p = *at(parent, j)?;
            if p != EMPTY {
                *at_mut(sibling, j)? = read(child, p)?;
                put(child, p, as_i64(j)?)?;
            }
        }
    }
    for i in 0..n {
        if *at(nv, i)? > 0 {
            let child_i = *at(child, i)?;
            if child_i != EMPTY {
                let mut fprev = EMPTY;
                let mut maxfrsize = EMPTY;
                let mut bigfprev = EMPTY;
                let mut bigf = EMPTY;
                let mut f = child_i;
                while f != EMPTY {
                    let frsize = read(fsize, f)?;
                    if frsize >= maxfrsize {
                        maxfrsize = frsize;
                        bigfprev = fprev;
                        bigf = f;
                    }
                    fprev = f;
                    f = read(sibling, f)?;
                }
                let fnext = read(sibling, bigf)?;
                if fnext != EMPTY {
                    if bigfprev == EMPTY {
                        *at_mut(child, i)? = fnext;
                    } else {
                        put(sibling, bigfprev, fnext)?;
                    }
                    put(sibling, bigf, EMPTY)?;
                    put(sibling, fprev, bigf)?;
                }
            }
        }
    }
    order.fill(EMPTY);
    let mut k = 0;
    for i in 0..n {
        if *at(parent, i)? == EMPTY && *at(nv, i)? > 0 {
            k = super::post_tree::raw(as_i64(i)?, k, child, sibling, order, stack)?;
        }
    }
    Ok(())
}
