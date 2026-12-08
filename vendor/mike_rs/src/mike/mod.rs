pub(crate) mod isogeny_chain;
pub(crate) mod mike_impl;
pub(crate) mod public_parameters;
pub(crate) mod test_data;

use crate::fields::{
    MikeIFp, MikeIFp2, MikeIIIFp, MikeIIIFp2, MikeSqiIFp, MikeSqiIFp2, MikeVFp, MikeVFp2,
};
use mike_impl::Mike;

// Generics required are the Fp, and Fp2 fields as well as the length of the secret key in bytes
type MikeI = Mike<MikeIFp, MikeIFp2, { public_parameters::N_I }>;
type MikeIII = Mike<MikeIIIFp, MikeIIIFp2, { public_parameters::N_III }>;
type MikeV = Mike<MikeVFp, MikeVFp2, { public_parameters::N_V }>;
type MikeP324_3 = Mike<MikeSqiIFp, MikeSqiIFp2, { public_parameters::N_P324_3 }>;

pub const MIKE_I: MikeI = MikeI::new(&public_parameters::MIKE_I_PARAMS);
pub const MIKE_III: MikeIII = MikeIII::new(&public_parameters::MIKE_III_PARAMS);
pub const MIKE_V: MikeV = MikeV::new(&public_parameters::MIKE_V_PARAMS);
/// MIKE at the SQIsign level-I prime `p = 3 * 2^324 - 1` with `e = 228`: the
/// parameter set added for sqisign-rs ("one key, both roles"); the other
/// sets and the code are upstream's.
pub const MIKE_P324_3: MikeP324_3 = MikeP324_3::new(&public_parameters::MIKE_P324_3_PARAMS);
