#![no_main]

use kira_umi::barcode::{ExtractedRead, ReadStructure};
use libfuzzer_sys::fuzz_target;

fuzz_target!(|data: &[u8]| {
    let Some((&split, content)) = data.split_first() else {
        return;
    };
    let (pattern, bases) = content.split_at(usize::from(split).min(content.len()));
    let Ok(pattern) = std::str::from_utf8(pattern) else {
        return;
    };
    let qualities: Vec<_> = bases.iter().map(|base| 33 + base % 94).collect();
    let mut output = ExtractedRead::default();
    for structure in [
        ReadStructure::pattern(pattern, false),
        ReadStructure::pattern(pattern, true),
        pattern.parse(),
        ReadStructure::regex(pattern),
    ]
    .into_iter()
    .flatten()
    {
        if structure
            .extract_into(bases, &qualities, &mut output)
            .is_ok()
        {
            assert_eq!(output.template.len(), output.template_quality.len());
            assert_eq!(output.umi.len(), output.umi_quality.len());
            assert_eq!(output.cell.len(), output.cell_quality.len());
            assert_eq!(output.sample.len(), output.sample_quality.len());
            assert!(
                output.template.len() + output.umi.len() + output.cell.len() + output.sample.len()
                    <= bases.len()
            );
        }
    }
});
