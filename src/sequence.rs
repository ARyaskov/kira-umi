use std::{error::Error, fmt};

/// An uppercase DNA identifier of 1 to 64 bases encoded in two bits per base.
///
/// ```
/// use kira_umi::PackedUmi;
/// let a = PackedUmi::encode(b"ACGT")?;
/// let b = PackedUmi::encode(b"ATGA")?;
/// assert_eq!(a.hamming(b)?, 2);
/// # Ok::<(), kira_umi::SequenceError>(())
/// ```
#[derive(Clone, Copy, Debug, Eq, Hash, Ord, PartialEq, PartialOrd)]
pub struct PackedUmi {
    bits: u128,
    length: u8,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum SequenceError {
    InvalidLength(usize),
    InvalidBase { index: usize, base: u8 },
    UnequalLengths { left: u8, right: u8 },
}

impl fmt::Display for SequenceError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match *self {
            Self::InvalidLength(length) => write!(f, "expected 1 to 64 bases, got {length}"),
            Self::InvalidBase { index, base } => {
                write!(
                    f,
                    "invalid DNA byte 0x{base:02x} at offset {index}; expected A/C/G/T"
                )
            }
            Self::UnequalLengths { left, right } => {
                write!(
                    f,
                    "Hamming distance requires equal lengths, got {left} and {right}"
                )
            }
        }
    }
}

impl Error for SequenceError {}

impl PackedUmi {
    pub fn encode(sequence: &[u8]) -> Result<Self, SequenceError> {
        let length = sequence.len();
        if !(1..=64).contains(&length) {
            return Err(SequenceError::InvalidLength(length));
        }
        let mut bits = 0;
        for (index, &base) in sequence.iter().enumerate() {
            let code = match base {
                b'A' => 0,
                b'C' => 1,
                b'G' => 2,
                b'T' => 3,
                _ => return Err(SequenceError::InvalidBase { index, base }),
            };
            bits = (bits << 2) | code;
        }
        Ok(Self {
            bits,
            length: length as u8,
        })
    }

    pub fn length(self) -> u8 {
        self.length
    }

    pub(crate) fn bits(self) -> u128 {
        self.bits
    }

    pub fn hamming(self, other: Self) -> Result<u8, SequenceError> {
        if self.length != other.length {
            return Err(SequenceError::UnequalLengths {
                left: self.length,
                right: other.length,
            });
        }
        Ok(hamming_bits(self.bits, other.bits))
    }
}

pub(crate) fn hamming_bits(left: u128, right: u128) -> u8 {
    let diff = left ^ right;
    ((diff | (diff >> 1)) & 0x5555_5555_5555_5555_5555_5555_5555_5555).count_ones() as u8
}

impl fmt::Display for PackedUmi {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        use fmt::Write;
        for position in (0..self.length).rev() {
            let code = (self.bits >> (position * 2)) & 3;
            f.write_char(char::from(b"ACGT"[code as usize]))?;
        }
        Ok(())
    }
}
