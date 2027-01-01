use std::{error::Error, fmt};

use crate::sequence::hamming_bits;

/// Exact distance kernel selected for the current process.
#[derive(Clone, Copy, Debug)]
pub struct Hardware(Kernel);

#[derive(Clone, Copy, Debug)]
enum Kernel {
    Scalar,
    #[cfg(target_arch = "x86_64")]
    Avx2,
    #[cfg(target_arch = "aarch64")]
    Neon,
}

/// The current process does not have the required instruction set.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct UnsupportedHardware;

impl fmt::Display for UnsupportedHardware {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("kira-umi requires x86_64 with OS-enabled AVX2 or aarch64 with NEON")
    }
}

impl Error for UnsupportedHardware {}

impl Hardware {
    /// Select the best kernel available at runtime, with a portable fallback.
    ///
    /// The result type is preserved for existing callers.
    pub fn detect() -> Result<Self, UnsupportedHardware> {
        #[cfg(target_arch = "x86_64")]
        if std::is_x86_feature_detected!("avx2") {
            return Ok(Self(Kernel::Avx2));
        }
        #[cfg(target_arch = "aarch64")]
        if std::arch::is_aarch64_feature_detected!("neon") {
            return Ok(Self(Kernel::Neon));
        }
        Ok(Self::scalar())
    }

    /// Select the portable packed-distance kernel explicitly.
    pub const fn scalar() -> Self {
        Self(Kernel::Scalar)
    }

    /// Kernel name for reproducible benchmark and diagnostic output.
    pub const fn kernel_name(self) -> &'static str {
        match self.0 {
            Kernel::Scalar => "scalar",
            #[cfg(target_arch = "x86_64")]
            Kernel::Avx2 => "avx2",
            #[cfg(target_arch = "aarch64")]
            Kernel::Neon => "neon",
        }
    }

    pub(crate) fn distances(self, query: u128, candidates: [u128; 2]) -> [u8; 2] {
        match self.0 {
            Kernel::Scalar => candidates.map(|candidate| hamming_bits(query, candidate)),
            #[cfg(target_arch = "x86_64")]
            // SAFETY: AVX2 was verified when constructing the private variant.
            Kernel::Avx2 => unsafe { distances(query, candidates) },
            #[cfg(target_arch = "aarch64")]
            // SAFETY: NEON was verified when constructing the private variant.
            Kernel::Neon => unsafe { distances(query, candidates) },
        }
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn distances(query: u128, candidates: [u128; 2]) -> [u8; 2] {
    use std::arch::x86_64::*;
    let [a, b] = candidates;
    let packed = _mm256_set_epi64x((b >> 64) as i64, b as i64, (a >> 64) as i64, a as i64);
    let reference = _mm256_set_epi64x(
        (query >> 64) as i64,
        query as i64,
        (query >> 64) as i64,
        query as i64,
    );
    let diff = _mm256_xor_si256(packed, reference);
    let mismatch = _mm256_and_si256(
        _mm256_or_si256(diff, _mm256_srli_epi64::<1>(diff)),
        _mm256_set1_epi8(0x55),
    );
    let lookup = _mm256_setr_epi8(
        0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3, 3, 4, 0, 1, 1, 2, 1, 2, 2, 3, 1, 2, 2, 3, 2, 3,
        3, 4,
    );
    let mask = _mm256_set1_epi8(0x0f);
    let low = _mm256_shuffle_epi8(lookup, _mm256_and_si256(mismatch, mask));
    let high = _mm256_shuffle_epi8(
        lookup,
        _mm256_and_si256(_mm256_srli_epi64::<4>(mismatch), mask),
    );
    let sums = _mm256_sad_epu8(_mm256_add_epi8(low, high), _mm256_setzero_si256());
    [
        (_mm256_extract_epi64::<0>(sums) + _mm256_extract_epi64::<1>(sums)) as u8,
        (_mm256_extract_epi64::<2>(sums) + _mm256_extract_epi64::<3>(sums)) as u8,
    ]
}

#[cfg(target_arch = "aarch64")]
#[target_feature(enable = "neon")]
unsafe fn distances(query: u128, candidates: [u128; 2]) -> [u8; 2] {
    use std::arch::aarch64::*;
    let mut result = [0; 2];
    for (candidate, distance) in candidates.into_iter().zip(&mut result) {
        let diff = (query ^ candidate).to_le_bytes();
        // SAFETY: diff has exactly 16 readable bytes and vld1q supports unaligned addresses.
        let diff = unsafe { vld1q_u8(diff.as_ptr()) };
        let mismatch = vandq_u8(vorrq_u8(diff, vshrq_n_u8::<1>(diff)), vdupq_n_u8(0x55));
        *distance = vaddvq_u8(vcntq_u8(mismatch));
    }
    result
}
