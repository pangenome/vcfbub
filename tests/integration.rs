use std::fs;
use std::path::PathBuf;
use std::process::Command;
use std::sync::atomic::{AtomicUsize, Ordering};

use sirocco::Format;
use sirocco::deflate::Level;

use vcfbub::filter::{FilterConfig, run_two_pass};

static TEST_COUNTER: AtomicUsize = AtomicUsize::new(0);

fn temp_path(name: &str) -> PathBuf {
    let id = TEST_COUNTER.fetch_add(1, Ordering::Relaxed);
    let mut p = std::env::temp_dir();
    p.push(format!("vcfbub_pr1_{}_{}_{}", std::process::id(), id, name));
    p
}

const VCF_HEADER: &str = "\
##fileformat=VCFv4.2
##INFO=<ID=LV,Number=1,Type=Integer,Description=\"Level in the snarl tree\">
##INFO=<ID=PS,Number=1,Type=String,Description=\"Parent snarl\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2
";

fn make_record(
    chrom: &str,
    pos: u64,
    id: &str,
    ref_a: &str,
    alt_a: &str,
    info: &str,
) -> String {
    format!("{chrom}\t{pos}\t{id}\t{ref_a}\t{alt_a}\t60\tPASS\t{info}\tGT\t0|0\t1|1\n")
}

fn run_two_pass_str(vcf: &str, config: &FilterConfig) -> String {
    let path = temp_path("two_pass.vcf");
    fs::write(&path, vcf).unwrap();
    let mut out = Vec::new();
    run_two_pass(&path, &mut out, config).unwrap();
    let _ = fs::remove_file(&path);
    String::from_utf8(out).unwrap()
}

fn data_ids(vcf_out: &str) -> Vec<&str> {
    vcf_out
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').nth(2).unwrap())
        .collect()
}

/// BGZF-compresses `raw` in blocks of at most 65280 input bytes, as bgzip does.
fn make_bgzf_block(raw: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    for part in raw.chunks(65280) {
        let gz = sirocco::compress(Format::Gzip, Level::DEFAULT, part);
        let bsize = u16::try_from(gz.len() + 8 - 1).unwrap();
        let block_start = out.len();
        out.extend_from_slice(&gz[..10]);
        out[block_start + 3] = 0x04;
        out.extend_from_slice(&6u16.to_le_bytes());
        out.extend_from_slice(b"BC");
        out.extend_from_slice(&2u16.to_le_bytes());
        out.extend_from_slice(&bsize.to_le_bytes());
        out.extend_from_slice(&gz[10..]);
    }
    out
}

/// `VCF_HEADER` as htslib (vcfbub 0.1.2) writes it: with the PASS filter second.
fn expected_header() -> String {
    VCF_HEADER.replacen(
        "\n",
        "\n##FILTER=<ID=PASS,Description=\"All filters passed\">\n",
        1,
    )
}

#[test]
fn compatible_ref_and_allele_length_filtering() {
    let mut vcf = String::from(VCF_HEADER);
    vcf.push_str(&make_record("chr1", 100, "long_ref", &"A".repeat(50), "A", "LV=0"));
    vcf.push_str(&make_record("chr1", 110, "child_ref", "A", "G", "LV=1;PS=long_ref"));
    vcf.push_str(&make_record("chr1", 200, "long_alt", "A", &"C".repeat(50), "LV=0"));
    vcf.push_str(&make_record("chr1", 300, "small", &"A".repeat(10), "C", "LV=0"));

    // -r 10 pops only long_ref (skipping ALT scan) and promotes child_ref
    let out_r = run_two_pass_str(
        &vcf,
        &FilterConfig {
            max_level: 0,
            max_ref_length: 10,
            ..Default::default()
        },
    );
    assert!(out_r.starts_with(&expected_header()));
    assert_eq!(data_ids(&out_r), vec!["child_ref", "long_alt", "small"]);

    // -a 10 pops both long_ref and long_alt
    let out_a = run_two_pass_str(
        &vcf,
        &FilterConfig {
            max_level: 0,
            max_allele_length: 10,
            ..Default::default()
        },
    );
    assert_eq!(data_ids(&out_a), vec!["child_ref", "small"]);
}

#[test]
fn cascading_pops_and_out_of_order_records() {
    let mut vcf = String::from(VCF_HEADER);
    vcf.push_str(&make_record("chr1", 100, "child", "A", "G", "LV=1;PS=parent"));
    vcf.push_str(&make_record("chr1", 100, "parent", &"A".repeat(100), "C", "LV=0"));
    vcf.push_str(&make_record("chr1", 200, "s0", &"A".repeat(100), "C", "LV=0"));
    vcf.push_str(&make_record("chr1", 210, "s1", &"A".repeat(80), "C", "LV=1;PS=s0"));
    vcf.push_str(&make_record("chr1", 220, "s2", "A", "G", "LV=2;PS=s1"));

    let out = run_two_pass_str(
        &vcf,
        &FilterConfig {
            max_level: 0,
            max_ref_length: 20,
            ..Default::default()
        },
    );
    assert_eq!(data_ids(&out), vec!["child", "s2"]);
}

#[test]
fn multi_member_gzip_and_bgzf_blocks() {
    let mut vcf = String::from(VCF_HEADER);
    for i in 0..400u64 {
        let pos = (i + 1) * 10;
        if i % 40 == 0 {
            vcf.push_str(&make_record("chr1", pos, &format!("big_{i}"), &"A".repeat(200), "C", "LV=0"));
        } else if i % 40 == 1 {
            let parent = i - 1;
            vcf.push_str(&make_record("chr1", pos, &format!("child_{i}"), "A", "G", &format!("LV=1;PS=big_{parent}")));
        } else {
            vcf.push_str(&make_record("chr1", pos, &format!("top_{i}"), "A", "G", "LV=0"));
        }
    }

    let cfg = FilterConfig {
        max_level: 0,
        max_ref_length: 100,
        ..Default::default()
    };
    let expected = run_two_pass_str(&vcf, &cfg);

    // Multi-member plain gzip + empty EOF block
    let bytes = vcf.as_bytes();
    let mut gz = Vec::new();
    for chunk in bytes.chunks(bytes.len() / 3 + 1) {
        gz.extend_from_slice(&sirocco::compress(Format::Gzip, Level::DEFAULT, chunk));
    }
    gz.extend_from_slice(&sirocco::compress(Format::Gzip, Level::DEFAULT, b""));
    let gz_path = temp_path("multi.vcf.gz");
    fs::write(&gz_path, &gz).unwrap();
    let mut out_gz = Vec::new();
    run_two_pass(&gz_path, &mut out_gz, &cfg).unwrap();
    assert_eq!(String::from_utf8(out_gz).unwrap(), expected);
    let _ = fs::remove_file(&gz_path);

    // BGZF blocks + mid-stream empty block + EOF block
    let mut bgzf = Vec::new();
    for (idx, chunk) in bytes.chunks(1500).enumerate() {
        bgzf.extend_from_slice(&make_bgzf_block(chunk));
        if idx == 5 {
            bgzf.extend_from_slice(&make_bgzf_block(b""));
        }
    }
    bgzf.extend_from_slice(&make_bgzf_block(b""));
    let bgzf_path = temp_path("bgzf.vcf.gz");
    fs::write(&bgzf_path, &bgzf).unwrap();
    let mut out_bgzf = Vec::new();
    run_two_pass(&bgzf_path, &mut out_bgzf, &cfg).unwrap();
    assert_eq!(String::from_utf8(out_bgzf).unwrap(), expected);
    let _ = fs::remove_file(&bgzf_path);
}

#[test]
fn large_buffer_boundary_monster_line_and_no_trailing_newline() {
    // >9 MiB line exercises both >256 KiB boundary and linear >8 MiB scratch cap/shrink.
    let mut vcf = String::from(VCF_HEADER);
    let huge_at = format!("LV=0;AT={}", ">1>2".repeat(2_300_000));
    vcf.push_str(&make_record("chr1", 100, "monster", &"A".repeat(200), "C", &huge_at));
    vcf.push_str("chr1\t120\tchild_no_nl\tA\tG\t60\tPASS\tLV=1;PS=monster\tGT\t0|0\t1|1");

    let cfg = FilterConfig {
        max_level: 0,
        max_ref_length: 100,
        ..Default::default()
    };
    assert_eq!(data_ids(&run_two_pass_str(&vcf, &cfg)), vec!["child_no_nl"]);

    let bgzf = make_bgzf_block(vcf.as_bytes());
    let bgzf_path = temp_path("monster.vcf.gz");
    fs::write(&bgzf_path, &bgzf).unwrap();
    let mut out = Vec::new();
    run_two_pass(&bgzf_path, &mut out, &cfg).unwrap();
    assert_eq!(data_ids(&String::from_utf8(out).unwrap()), vec!["child_no_nl"]);
    let _ = fs::remove_file(&bgzf_path);
}

#[test]
fn cli_preserves_exact_original_flags_headers_and_debug_pos() {
    let bin = env!("CARGO_BIN_EXE_vcfbub");

    let mut vcf = String::from(VCF_HEADER);
    vcf.push_str(&make_record("chr1", 100, "big", &"A".repeat(100), "C", "LV=0"));
    vcf.push_str(&make_record("chr1", 110, "small_child", "A", "G", "LV=1;PS=big"));

    let in_path = temp_path("cli.vcf");
    fs::write(&in_path, &vcf).unwrap();

    // -i is required; -d prints 0-based POS (99); header has NO ##vcfbub_command line
    let out = Command::new(bin)
        .args(["-i", in_path.to_str().unwrap(), "-l", "0", "-r", "20", "-d"])
        .output()
        .unwrap();
    assert!(out.status.success());
    let stdout = String::from_utf8(out.stdout).unwrap();
    let stderr = String::from_utf8(out.stderr).unwrap();
    assert!(!stdout.contains("##vcfbub_command="));
    assert!(stdout.starts_with(&expected_header()));
    assert_eq!(data_ids(&stdout), vec!["small_child"]);
    assert_eq!(stderr.trim(), "popped big 99");

    // Positional file without -i is rejected (strict CLI compatibility)
    let bad = Command::new(bin).arg(in_path.to_str().unwrap()).output().unwrap();
    assert!(!bad.status.success());

    let _ = fs::remove_file(&in_path);
}

#[test]
fn multi_chunk_bgzf_monster_line_with_alt_and_ref_filters() {
    let mut vcf = String::from(VCF_HEADER);
    let huge_at = format!("LV=0;AT={}", ">1>2".repeat(1_400_000));
    vcf.push_str(&make_record("chr1", 100, "huge_alt", "A", &"C".repeat(500), &huge_at));
    vcf.push_str(&make_record("chr1", 110, "child_alt", "A", "G", "LV=1;PS=huge_alt"));
    vcf.push_str(&make_record("chr1", 200, "huge_kept", "A", "G", &huge_at));

    let mut bgzf = Vec::new();
    for chunk in vcf.as_bytes().chunks(60_000) {
        bgzf.extend_from_slice(&make_bgzf_block(chunk));
    }
    bgzf.extend_from_slice(&make_bgzf_block(b""));
    let bgzf_path = temp_path("multi_chunk.vcf.gz");
    fs::write(&bgzf_path, &bgzf).unwrap();

    // -r 100 keeps huge_alt & huge_kept, drops child_alt
    let cfg_r = FilterConfig {
        max_level: 0,
        max_ref_length: 100,
        ..Default::default()
    };
    let mut out_r = Vec::new();
    run_two_pass(&bgzf_path, &mut out_r, &cfg_r).unwrap();
    assert_eq!(
        data_ids(&String::from_utf8(out_r).unwrap()),
        vec!["huge_alt", "huge_kept"]
    );

    // -a 100 pops huge_alt (across multi-chunk ALT/INFO), promotes child_alt, keeps huge_kept
    let cfg_a = FilterConfig {
        max_level: 0,
        max_allele_length: 100,
        ..Default::default()
    };
    let mut out_a = Vec::new();
    run_two_pass(&bgzf_path, &mut out_a, &cfg_a).unwrap();
    assert_eq!(
        data_ids(&String::from_utf8(out_a).unwrap()),
        vec!["child_alt", "huge_kept"]
    );

    let _ = fs::remove_file(&bgzf_path);
}

/// Expected output recorded from vcfbub 0.1.2 (rust-htslib): htslib header rewriting,
/// a '.' ID popped and its '.' PS child rescued, `LV=.` kept, final newline added.
#[test]
fn htslib_compatible_header_missing_values_and_final_newline() {
    let input = concat!(
        "##fileformat=VCFv4.2\n",
        "##foo=bar\n",
        "##FILTER=<ID=PASS,Description=\"custom\">\n",
        "##foo=baz\n",
        "##foo=bar\n",
        "##META=<Type=x,Number=1>\n",
        "##META=<Type=x,Number=1>\n",
        "##INFO=<ID=LV,Number=1,Type=Integer,Description=\"Level\">\n",
        "##INFO=<ID=PS,Number=1,Type=String,Description=\"Parent\">\n",
        "##INFO=<ID=LV,Number=1,Type=Integer,Description=\"dup\">\n",
        "##contig=<ID=chr1>\n",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
        "chr1\t100\t.\tAAAAAAAAAAAAAAAAAAAA\tC\t60\t.\tLV=0\tGT\t0|1\n",
        "chr1\t101\tdot_parent\tA\tG\t60\t.\tLV=1;PS=.\tGT\t0|1\n",
        "chr1\t102\tmissing_lv\tA\tG\t60\t.\tLV=.\tGT\t0|1\n",
        "chr1\t103\tdeep\tA\tG\t60\t.\tLV=2;PS=x\tGT\t0|1\n",
        "chr1\t104\tlast\tA\tG\t60\t.\tLV=0\tGT\t0|1",
    );
    let expected = concat!(
        "##fileformat=VCFv4.2\n",
        "##FILTER=<ID=PASS,Description=\"All filters passed\">\n",
        "##foo=bar\n",
        "##foo=baz\n",
        "##META=<Type=x,Number=1>\n",
        "##META=<Type=x,Number=1>\n",
        "##INFO=<ID=LV,Number=1,Type=Integer,Description=\"Level\">\n",
        "##INFO=<ID=PS,Number=1,Type=String,Description=\"Parent\">\n",
        "##contig=<ID=chr1>\n",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
        "chr1\t101\tdot_parent\tA\tG\t60\t.\tLV=1;PS=.\tGT\t0|1\n",
        "chr1\t102\tmissing_lv\tA\tG\t60\t.\tLV=.\tGT\t0|1\n",
        "chr1\t104\tlast\tA\tG\t60\t.\tLV=0\tGT\t0|1\n",
    );
    let cfg = FilterConfig {
        max_level: 0,
        max_ref_length: 10,
        ..Default::default()
    };
    assert_eq!(run_two_pass_str(input, &cfg), expected);
}

#[test]
fn rejects_bcf_and_oversized_bgzf_blocks() {
    let cfg = FilterConfig::default();
    let bcf_path = temp_path("in.bcf");
    fs::write(&bcf_path, make_bgzf_block(b"BCF\x02\x02\x00\x00")).unwrap();
    let err = run_two_pass(&bcf_path, &mut Vec::new(), &cfg).unwrap_err();
    assert!(err.to_string().contains("BCF input is not supported"));
    let _ = fs::remove_file(&bcf_path);

    let mut block = make_bgzf_block(VCF_HEADER.as_bytes());
    let n = block.len();
    block[n - 4..].copy_from_slice(&70000u32.to_le_bytes());
    let big_path = temp_path("big_isize.vcf.gz");
    fs::write(&big_path, block).unwrap();
    let err = run_two_pass(&big_path, &mut Vec::new(), &cfg).unwrap_err();
    assert!(err.to_string().contains("more than 65536"));
    let _ = fs::remove_file(&big_path);
}

/// Cases where vcfbub 0.1.2 (rust-htslib) was checked by hand: an empty `LV=` is kept,
/// a `,ID=` inside a quoted value is not an ID, and a header-only file gets a final newline.
#[test]
fn htslib_compatible_empty_lv_quoted_id_and_header_only_newline() {
    let cfg = FilterConfig {
        max_level: 0,
        ..Default::default()
    };
    let mut vcf = String::from(VCF_HEADER);
    vcf.push_str(&make_record("chr1", 100, "empty_lv", "A", "G", "LV="));
    vcf.push_str(&make_record("chr1", 110, "deep", "A", "G", "LV=1;PS=x"));
    assert_eq!(data_ids(&run_two_pass_str(&vcf, &cfg)), vec!["empty_lv"]);

    let quoted = "##INFO=<Description=\"has ,ID=LV, inside\",ID=CC,Number=1,Type=String>\n";
    let vcf = VCF_HEADER.replacen("#CHROM", &format!("{quoted}#CHROM"), 1);
    let out = run_two_pass_str(&vcf, &cfg);
    assert_eq!(out, expected_header().replacen("#CHROM", &format!("{quoted}#CHROM"), 1));

    let header_only = VCF_HEADER.trim_end_matches('\n');
    assert_eq!(run_two_pass_str(header_only, &cfg), expected_header());
}
