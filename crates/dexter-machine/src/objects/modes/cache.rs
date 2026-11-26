//! Definition of the [`ModeCache`] type.

#![expect(clippy::missing_docs_in_private_items, reason = "self-explanatory")]

use crate::{Accelerator, MagneticFlux};

/// Container for a [`crate::Mode`] object's cached values.
#[non_exhaustive]
#[derive(Clone, Debug)]
pub struct ModeCache {
    pub(crate) hits: usize,
    pub(crate) misses: usize,
    pub(crate) flux: MagneticFlux,
    pub(crate) theta: f64,
    pub(crate) zeta: f64,
    pub(crate) t: f64,
    pub(crate) mod_arg: f64,
    pub(crate) sin: f64,
    pub(crate) cos: f64,
    pub(crate) alpha: f64,
    pub(crate) dalpha: f64,
    pub(crate) phi: f64,
    pub(crate) dphi: f64,
    pub(crate) phase: f64,
    pub(crate) dphase: f64,
    pub(crate) acc: Accelerator,
}

impl Default for ModeCache {
    fn default() -> Self {
        Self {
            hits: 0,
            misses: 0,
            // Avoid NAN propagation in newly initialized caches, as they will raise FPEs
            flux: MagneticFlux::Toroidal(f64::MIN_POSITIVE),
            theta: f64::MIN_POSITIVE,
            zeta: f64::MIN_POSITIVE,
            t: f64::MIN_POSITIVE,
            mod_arg: f64::NAN,
            sin: f64::NAN,
            cos: f64::NAN,
            alpha: f64::NAN,
            dalpha: f64::NAN,
            phi: f64::NAN,
            dphi: f64::NAN,
            phase: f64::NAN,
            dphase: f64::NAN,
            acc: Default::default(),
        }
    }
}

impl ModeCache {
    /// Returns the number of the cache's hits.
    #[must_use]
    pub fn hits(&self) -> usize {
        self.hits
    }

    /// Returns the number of the cache's misses.
    #[must_use]
    pub fn misses(&self) -> usize {
        self.misses
    }

    /// Returns `true` if the cache's dynamical variables are up to date.
    pub(crate) fn is_updated(&mut self, flux: MagneticFlux, theta: f64, zeta: f64, t: f64) -> bool {
        #[expect(
            clippy::float_cmp,
            reason = "we want a cache hit only if all values are exactly equal"
        )]
        if (self.flux == flux) && (self.theta == theta) && (self.zeta == zeta) && (self.t == t) {
            self.hits += 1;
            true
        } else {
            self.misses += 1;
            false
        }
    }
}
