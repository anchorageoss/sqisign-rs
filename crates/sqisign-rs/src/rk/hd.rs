//! BIP32-shaped profiles of `RandSK` on the signer's side, matching
//! [`sqisign_verify::rk::hd`]: the signing keys of unhardened and hardened
//! children, of a Taproot-shaped output and of a silent-payment output.
//! Each is `RandSK(sk, rho)` for the `rho` the verifier-side module
//! defines; the hardened `rho` is `SHA3-256("sqisign-rs-hd-hardened" || sk
//! || index)` over the secret key's bytes, so only the holder can compute
//! it. Domain strings and the path format are provisional.
//!
//! A child made by `RandPK` / `RandSK`, hardened or not, signs but does not
//! do key agreement: it is not a MIKE key. A child that does both is a new
//! MIKE key pair drawn from the wallet's seed, turned into a signing key by
//! [`crate::SigningKey::from_mike_secret`] (the example `bitcoin_checklist`
//! shows one).

use crate::{SigningKey, SigningLevel};
use sqisign_verify::rk::hd::{child_rho, rho, silent_payment_rho, tweak_rho, HD_HARDENED_DS};
use sqisign_verify::PublicKey;
use zeroize::Zeroizing;

/// `rho` of the hardened child `index` of `sk` (BIP32 `CKDpriv` shape):
/// `SHA3-256("sqisign-rs-hd-hardened" || sk || index)` over the secret
/// key's bytes, so a holder of the public key alone cannot compute it.
/// The value is a secret: with the public key it gives the child's public
/// key, which a hardened derivation keeps from holders of the public key.
/// It is returned in a buffer zeroized on drop.
pub fn hardened_rho<L: SigningLevel>(sk: &SigningKey<L>, index: u32) -> Zeroizing<[u8; 32]> {
    let b = sk.to_bytes();
    Zeroizing::new(rho(HD_HARDENED_DS, &[&b, &index.to_le_bytes()]))
}

impl<L: SigningLevel> SigningKey<L> {
    /// The unhardened child's signing key: `RandSK(sk, child_rho(vk,
    /// index))`, the key of
    /// [`sqisign_verify::rk::hd::derive_child_unhardened`]. Experimental.
    pub fn derive_child_unhardened(&self, index: u32) -> Option<Self> {
        self.randomise(&child_rho(self.public_key(), index))
    }

    /// The hardened child: its signing key and its public key, both from
    /// the secret alone. Experimental.
    pub fn derive_child_hardened(&self, index: u32) -> Option<(Self, PublicKey<L>)> {
        let r = hardened_rho(self, index);
        let sk = self.randomise(&r[..])?;
        let vk = self.public_key().randomise(&r[..])?;
        Some((sk, vk))
    }

    /// The key path of a Taproot-shaped output: the signing key of
    /// [`sqisign_verify::rk::hd::tweak_public_key`] of this key's public
    /// key. Experimental.
    pub fn tweak(&self, root: &[u8; 32]) -> Option<Self> {
        self.randomise(&tweak_rho(self.public_key(), root))
    }

    /// The spending key of a silent-payment output
    /// ([`sqisign_verify::rk::hd::silent_payment_output`]) from the shared
    /// secret the recipient recomputes. Experimental.
    pub fn silent_payment_spend(&self, shared: &[u8], k: u32) -> Option<Self> {
        self.randomise(&silent_payment_rho(shared, k))
    }
}
