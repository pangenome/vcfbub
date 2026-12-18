use std::fs;
use std::io::Write;
use std::path::PathBuf;
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicUsize, Ordering};

use sirocco::Format;
use sirocco::deflate::Level;

use vcfbub::filter::{FilterConfig, run_streaming, run_two_pass};
use vcfbub::gzip::InputReader;
use vcfbub::vcf::{alt_has_symbolic, compute_allele_lengths, parse_info, parse_vcf_fields};

static TEST_COUNTER: AtomicUsize = AtomicUsize::new(0);

fn temp_path(name: &str) -> PathBuf {
    let id = TEST_COUNTER.fetch_add(1, Ordering::Relaxed);
    let mut p = std::env::temp_dir();
    p.push(format!("vcfbub_test_{}_{}_{}", std::process::id(), id, name));
    p
}

const VCF_HEADER: &str = "\
##fileformat=VCFv4.2
##INFO=<ID=LV,Number=1,Type=Integer,Description=\"Level in the snarl tree\">
##INFO=<ID=PS,Number=1,Type=String,Description=\"Parent snarl\">
##INFO=<ID=SVLEN,Number=.,Type=Integer,Description=\"SV length\">
##INFO=<ID=END,Number=1,Type=Integer,Description=\"End position\">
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

fn run_streaming_str(vcf: &str, config: &FilterConfig) -> String {
    let mut reader = InputReader::from_read(
        Box::new(std::io::Cursor::new(vcf.as_bytes().to_vec())),
        config.threads,
    )
    .unwrap();
    let mut out = Vec::new();
    run_streaming(&mut reader, &mut out, config).unwrap();
    String::from_utf8(out).unwrap()
}

fn data_ids(vcf_out: &str) -> Vec<&str> {
    vcf_out
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(|l| l.split('\t').nth(2).unwrap())
        .collect()
}

#[test]
fn multi_member_gzip_and_bgzf_eof_block() {
    let mut vcf = String::from(VCF_HEADER);
    vcf.push_str(&make_record("chr1", 100, "s0", &"A".repeat(200), "C", "LV=0"));
    vcf.push_str(&make_record("chr1", 120, "s1", "G", "T", "LV=1;PS=s0"));
    vcf.push_str(&make_record("chr1", 500, "s2", "A", "C", "LV=0"));
    vcf.push_str(&make_record("chr1", 600, "s3", "T", "G", "LV=1;PS=s2"));

    // Split into 3 compressed gzip members + 1 empty gzip EOF member (simulating BGZF).
    let bytes = vcf.as_bytes();
    let c1 = bytes.len() / 3;
    let c2 = 2 * bytes.len() / 3;
    let mut gz = Vec::new();
    gz.extend_from_slice(&sirocco::compress(Format::Gzip, Level::DEFAULT, &bytes[..c1]));
    gz.extend_from_slice(&sirocco::compress(Format::Gzip, Level::DEFAULT, &bytes[c1..c2]));
    gz.extend_from_slice(&sirocco::compress(Format::Gzip, Level::DEFAULT, &bytes[c2..]));
    // Empty gzip member (20+ bytes, like BGZF's 28-byte EOF block)
    gz.extend_from_slice(&sirocco::compress(Format::Gzip, Level::DEFAULT, b""));

    let gz_path = temp_path("multi.vcf.gz");
    fs::write(&gz_path, &gz).unwrap();

    let cfg = FilterConfig {
        max_level: 0,
        max_ref_length: 100,
        ..Default::default()
    };

    // Two-pass file mode
    let mut two_pass_out = Vec::new();
    run_two_pass(&gz_path, &mut two_pass_out, &cfg).unwrap();
    assert_eq!(data_ids(&String::from_utf8(two_pass_out).unwrap()), vec!["s1", "s2"]);

    // Streaming mode via InputReader on compressed bytes (threads=4 falls back to MultiGzipReader)
    let mut reader = InputReader::from_read(Box::new(std::io::Cursor::new(gz)), 4).unwrap();
    let mut stream_out = Vec::new();
    run_streaming(&mut reader, &mut stream_out, &cfg).unwrap();
    assert_eq!(data_ids(&String::from_utf8(stream_out).unwrap()), vec!["s1", "s2"]);

    let _ = fs::remove_file(&gz_path);
}

#[test]
fn length_filters_distinguish_ref_alt_allele_and_indel() {
    let mut vcf = String::from(VCF_HEADER);
    // Long REF, short ALT (deletion)
    vcf.push_str(&make_record("chr1", 100, "long_ref", &"A".repeat(50), "A", "LV=0"));
    // Short REF, long ALT (insertion)
    vcf.push_str(&make_record("chr1", 200, "long_alt", "A", &"C".repeat(50), "LV=0"));
    // Balanced inversion (long REF and ALT, indel=0)
    vcf.push_str(&make_record(
        "chr1",
        300,
        "balanced_inv",
        &"A".repeat(50),
        &"T".repeat(50),
        "LV=0",
    ));
    // Exact boundary length 10
    vcf.push_str(&make_record("chr1", 400, "len_10", &"A".repeat(10), "C", "LV=0"));
    // Boundary length 11
    vcf.push_str(&make_record("chr1", 500, "len_11", &"A".repeat(11), "C", "LV=0"));

    // -r 10: pops > 10 REF (long_ref, balanced_inv, len_11); keeps long_alt & len_10
    let out_r = run_two_pass_str(
        &vcf,
        &FilterConfig {
            max_ref_length: 10,
            ..Default::default()
        },
    );
    assert_eq!(data_ids(&out_r), vec!["long_alt", "len_10"]);

    // -a 10: pops > 10 any allele (only len_10 kept)
    let out_a = run_two_pass_str(
        &vcf,
        &FilterConfig {
            max_allele_length: 10,
            ..Default::default()
        },
    );
    assert_eq!(data_ids(&out_a), vec!["len_10"]);

    // --max-alt-length 10: pops only long_alt & balanced_inv
    let out_alt = run_two_pass_str(
        &vcf,
        &FilterConfig {
            max_alt_length: 10,
            ..Default::default()
        },
    );
    assert_eq!(data_ids(&out_alt), vec!["long_ref", "len_10", "len_11"]);

    // Asymmetric: -r 100 --max-alt-length 10 keeps long_ref (REF=50<=100, ALT=1<=10), pops long_alt
    let out_asym = run_two_pass_str(
        &vcf,
        &FilterConfig {
            max_ref_length: 100,
            max_alt_length: 10,
            ..Default::default()
        },
    );
    assert_eq!(data_ids(&out_asym), vec!["long_ref", "len_10", "len_11"]);

    // --max-indel-length 10: keeps balanced_inv (|50-50|=0), len_10 (|1-10|=9), len_11 (|1-11|=10)
    let out_indel = run_two_pass_str(
        &vcf,
        &FilterConfig {
            max_indel_length: 10,
            ..Default::default()
        },
    );
    assert_eq!(data_ids(&out_indel), vec!["balanced_inv", "len_10", "len_11"]);
}

#[test]
fn multiallelic_spanning_monomorphic_and_symbolic_svs() {
    let mut svlens = Vec::new();

    // Multiallelic with '*' spanning deletion and monomorphic '.'
    let line_star = make_record("chr1", 10, "star", "ACGT", "A,*", "LV=0");
    let f_star = parse_vcf_fields(line_star.as_bytes()).unwrap();
    let i_star = parse_info(f_star.info, alt_has_symbolic(f_star.alt_field), &mut svlens).unwrap();
    let l_star = compute_allele_lengths(f_star.pos, f_star.ref_allele, f_star.alt_field, &svlens, i_star.end, true);
    assert_eq!(l_star.ref_len, 4);
    assert_eq!(l_star.max_alt_len, 1);
    assert_eq!(l_star.max_indel_len, 3);

    let line_dot = make_record("chr1", 20, "mono", "AC", ".", "LV=0");
    let f_dot = parse_vcf_fields(line_dot.as_bytes()).unwrap();
    let i_dot = parse_info(f_dot.info, alt_has_symbolic(f_dot.alt_field), &mut svlens).unwrap();
    let l_dot = compute_allele_lengths(f_dot.pos, f_dot.ref_allele, f_dot.alt_field, &svlens, i_dot.end, true);
    assert_eq!(l_dot.ref_len, 2);
    assert_eq!(l_dot.max_alt_len, 0);
    assert_eq!(l_dot.max_indel_len, 0);

    // Symbolic <DEL> without SVLEN or END: literal "<DEL>" (len 5) must NOT trigger --max-alt-length 4
    let line_bare_sym = make_record("chr1", 30, "bare_sym", "A", "<DEL>", "LV=0");
    let f_bare = parse_vcf_fields(line_bare_sym.as_bytes()).unwrap();
    let i_bare = parse_info(f_bare.info, alt_has_symbolic(f_bare.alt_field), &mut svlens).unwrap();
    let l_bare = compute_allele_lengths(f_bare.pos, f_bare.ref_allele, f_bare.alt_field, &svlens, i_bare.end, true);
    assert_eq!(l_bare.max_alt_len, 0);
    assert_eq!(l_bare.max_indel_len, 0);

    // Symbolic <DEL> with SVLEN and END
    let line_del = make_record("chr1", 100, "sym_del", "N", "<DEL>", "LV=0;SVLEN=-5000;END=5100");
    let f_del = parse_vcf_fields(line_del.as_bytes()).unwrap();
    let i_del = parse_info(f_del.info, alt_has_symbolic(f_del.alt_field), &mut svlens).unwrap();
    let l_del = compute_allele_lengths(f_del.pos, f_del.ref_allele, f_del.alt_field, &svlens, i_del.end, true);
    assert_eq!(l_del.ref_len, 5001);
    assert_eq!(l_del.max_alt_len, 1);
    assert_eq!(l_del.max_indel_len, 5000);

    // Symbolic <INS> with SVLEN
    let line_ins = make_record("chr1", 200, "sym_ins", "N", "<INS>", "LV=0;SVLEN=2500");
    let f_ins = parse_vcf_fields(line_ins.as_bytes()).unwrap();
    let i_ins = parse_info(f_ins.info, alt_has_symbolic(f_ins.alt_field), &mut svlens).unwrap();
    let l_ins = compute_allele_lengths(f_ins.pos, f_ins.ref_allele, f_ins.alt_field, &svlens, i_ins.end, true);
    assert_eq!(l_ins.ref_len, 1);
    assert_eq!(l_ins.max_alt_len, 2501);
    assert_eq!(l_ins.max_indel_len, 2500);
}

#[test]
fn snarl_tree_cascading_pops_and_unpopped_ancestor_regression() {
    let mut vcf = String::from(VCF_HEADER);
    // Cascade: s0 (LV=0, oversized) -> s1 (LV=1, oversized) -> s2 (LV=2, oversized) -> s3 (LV=3, small)
    vcf.push_str(&make_record("chr1", 100, "s0", &"A".repeat(100), "C", "LV=0"));
    vcf.push_str(&make_record("chr1", 110, "s1", &"A".repeat(80), "C", "LV=1;PS=s0"));
    vcf.push_str(&make_record("chr1", 120, "s2", &"A".repeat(60), "C", "LV=2;PS=s1"));
    vcf.push_str(&make_record("chr1", 130, "s3", "A", "G", "LV=3;PS=s2"));

    // REGRESSION CASE:
    // k0 (LV=0, small -> KEPT!) contains k1 (LV=1, small -> dropped)
    // and k2 (LV=2, PS=k1, oversized!) which contains k3 (LV=3, PS=k2, small).
    // k2 is inside an unpopped LV=0, so k2 was never reached/popped -> k3 MUST NOT leak!
    vcf.push_str(&make_record("chr1", 1000, "k0", "AC", "AT", "LV=0"));
    vcf.push_str(&make_record("chr1", 1001, "k1", "A", "G", "LV=1;PS=k0"));
    vcf.push_str(&make_record("chr1", 1002, "k2", &"A".repeat(50), "C", "LV=2;PS=k1"));
    vcf.push_str(&make_record("chr1", 1005, "k3", "C", "T", "LV=3;PS=k2"));

    let cfg = FilterConfig {
        max_level: 0,
        max_ref_length: 20,
        ..Default::default()
    };

    let out_two_pass = run_two_pass_str(&vcf, &cfg);
    assert_eq!(data_ids(&out_two_pass), vec!["s3", "k0"]);

    let out_streaming = run_streaming_str(&vcf, &cfg);
    assert_eq!(data_ids(&out_streaming), vec!["s3", "k0"]);
}

#[test]
fn out_of_order_records_resolved_in_two_pass() {
    let mut vcf = String::from(VCF_HEADER);
    // Child appears BEFORE parent (possible after bcftools sort on same POS)
    vcf.push_str(&make_record("chr1", 100, "child", "A", "G", "LV=1;PS=parent"));
    vcf.push_str(&make_record("chr1", 100, "parent", &"A".repeat(100), "C", "LV=0"));

    let cfg = FilterConfig {
        max_level: 0,
        max_ref_length: 20,
        ..Default::default()
    };

    let out = run_two_pass_str(&vcf, &cfg);
    assert_eq!(data_ids(&out), vec!["child"]);
}

#[test]
fn duplicate_cyclic_ids_and_cross_chromosome_isolation() {
    let mut vcf = String::from(VCF_HEADER);
    // Short copy of cyc1 on chr1 at POS=100 (KEPT)
    vcf.push_str(&make_record("chr1", 100, "cyc1", "AC", "AG", "LV=0"));
    vcf.push_str(&make_record("chr1", 101, "child_at_short", "C", "T", "LV=1;PS=cyc1"));
    // Oversized copy of cyc1 on chr1 at POS=50000 (POPPED)
    vcf.push_str(&make_record("chr1", 50000, "cyc1", &"A".repeat(500), "G", "LV=0"));
    vcf.push_str(&make_record("chr1", 50100, "child_at_long", "T", "C", "LV=1;PS=cyc1"));
    // Same ID cyc1 on chr2 (small -> KEPT); its child must NOT be promoted by chr1's popped cyc1
    vcf.push_str(&make_record("chr2", 50100, "cyc1", "AA", "AT", "LV=0"));
    vcf.push_str(&make_record("chr2", 50101, "chr2_child", "A", "G", "LV=1;PS=cyc1"));

    let cfg = FilterConfig {
        max_level: 0,
        max_ref_length: 20,
        ..Default::default()
    };

    let out_two_pass = run_two_pass_str(&vcf, &cfg);
    assert_eq!(data_ids(&out_two_pass), vec!["cyc1", "child_at_long", "cyc1"]);

    let out_streaming = run_streaming_str(&vcf, &cfg);
    assert_eq!(data_ids(&out_streaming), vec!["cyc1", "child_at_long", "cyc1"]);
}

#[test]
fn empty_dot_ids_and_missing_tags() {
    let mut vcf = String::from(VCF_HEADER);
    // Oversized record with ID='.' must NOT match PS='.' or empty PS
    vcf.push_str(&make_record("chr1", 100, ".", &"A".repeat(100), "C", "LV=0"));
    // Nested record with PS='.' and LV=1 should NOT be promoted
    vcf.push_str(&make_record("chr1", 105, "nested_no_ps", "A", "G", "LV=1;PS=."));
    // Record missing LV altogether defaults to LV=0
    vcf.push_str(&make_record("chr1", 200, "no_lv", "A", "G", "."));

    let cfg = FilterConfig {
        max_level: 0,
        max_ref_length: 20,
        ..Default::default()
    };

    assert_eq!(data_ids(&run_two_pass_str(&vcf, &cfg)), vec!["no_lv"]);
    assert_eq!(data_ids(&run_streaming_str(&vcf, &cfg)), vec!["no_lv"]);
}

#[test]
fn keep_childless_behavior_and_streaming_rejection() {
    let mut vcf = String::from(VCF_HEADER);
    // Leaf oversized bubble with no children -> kept!
    vcf.push_str(&make_record("chr1", 100, "leaf_big", &"A".repeat(100), "C", "LV=0"));
    // Parent oversized bubble with an oversized childless child -> parent popped, child kept!
    vcf.push_str(&make_record("chr1", 1000, "parent_big", &"A".repeat(200), "C", "LV=0"));
    vcf.push_str(&make_record("chr1", 1050, "child_big_leaf", &"G".repeat(80), "T", "LV=1;PS=parent_big"));
    // Unpopped small parent with oversized childless child -> child still dropped!
    vcf.push_str(&make_record("chr1", 2000, "small_parent", "AC", "AT", "LV=0"));
    vcf.push_str(&make_record("chr1", 2001, "child_of_small", &"G".repeat(80), "T", "LV=1;PS=small_parent"));

    let cfg = FilterConfig {
        max_level: 0,
        max_ref_length: 20,
        keep_childless: true,
        ..Default::default()
    };

    let out = run_two_pass_str(&vcf, &cfg);
    assert_eq!(data_ids(&out), vec!["leaf_big", "child_big_leaf", "small_parent"]);

    // Combining keep_childless with streaming must error cleanly.
    let mut reader = InputReader::from_read(Box::new(std::io::Cursor::new(vcf.into_bytes())), 1).unwrap();
    let mut dummy = Vec::new();
    let err = run_streaming(&mut reader, &mut dummy, &cfg).unwrap_err();
    assert_eq!(err.kind(), std::io::ErrorKind::InvalidInput);
}

#[test]
fn cli_binary_modes_and_header() {
    let bin = env!("CARGO_BIN_EXE_vcfbub");

    let mut vcf = String::from(VCF_HEADER);
    vcf.push_str(&make_record("chr1", 100, "big", &"A".repeat(100), "C", "LV=0"));
    vcf.push_str(&make_record("chr1", 110, "small_child", "A", "G", "LV=1;PS=big"));

    let in_path = temp_path("cli_in.vcf");
    let out_path = temp_path("cli_out.vcf");
    fs::write(&in_path, &vcf).unwrap();

    // 1. -i and -o
    let status = Command::new(bin)
        .args(["-i", in_path.to_str().unwrap(), "-o", out_path.to_str().unwrap(), "-l", "0", "-r", "20"])
        .status()
        .unwrap();
    assert!(status.success());
    let out_txt = fs::read_to_string(&out_path).unwrap();
    assert!(out_txt.contains("##vcfbub_command="));
    assert_eq!(data_ids(&out_txt), vec!["small_child"]);

    // 2. Positional file
    let pos_out = Command::new(bin)
        .args(["-l", "0", "-r", "20", in_path.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(pos_out.status.success());
    assert_eq!(data_ids(&String::from_utf8(pos_out.stdout).unwrap()), vec!["small_child"]);

    // 3. Stdin via '-' and via omitted input
    for extra in [&[][..], &["-"][..]] {
        let mut child = Command::new(bin)
            .args(["-l", "0", "-r", "20"])
            .args(extra)
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .spawn()
            .unwrap();
        child.stdin.as_mut().unwrap().write_all(vcf.as_bytes()).unwrap();
        let output = child.wait_with_output().unwrap();
        assert!(output.status.success());
        assert_eq!(data_ids(&String::from_utf8(output.stdout).unwrap()), vec!["small_child"]);
    }

    // 4. --keep-childless + --streaming errors
    let bad = Command::new(bin)
        .args(["--keep-childless", "--streaming", in_path.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(!bad.status.success());

    // 5. --version reports Cargo.toml version
    let ver = Command::new(bin).arg("--version").output().unwrap();
    assert!(ver.status.success());
    assert!(String::from_utf8(ver.stdout).unwrap().contains("0.1.2"));

    let _ = fs::remove_file(&in_path);
    let _ = fs::remove_file(&out_path);
}

#[test]
fn large_single_gzip_member_exercises_make_room() {
    // Construct >400 KiB in a single gzip member so MultiGzipReader exercises make_room (>256 KiB).
    let mut vcf = String::from(VCF_HEADER);
    for i in 0..3000u64 {
        let pos = i * 100 + 1;
        let id = format!("s{i}");
        let genotypes = "0|0\t".repeat(30);
        vcf.push_str(&format!(
            "chr1\t{pos}\t{id}\tA\tC\t60\tPASS\tLV=0\tGT\t{genotypes}1|1\n"
        ));
    }
    assert!(vcf.len() > 400 * 1024);

    let gz = sirocco::compress(Format::Gzip, Level::DEFAULT, vcf.as_bytes());
    let gz_path = temp_path("large_single.vcf.gz");
    fs::write(&gz_path, &gz).unwrap();

    let cfg = FilterConfig {
        max_level: 0,
        max_ref_length: 100,
        ..Default::default()
    };

    let mut two_pass_out = Vec::new();
    run_two_pass(&gz_path, &mut two_pass_out, &cfg).unwrap();
    assert_eq!(data_ids(&String::from_utf8(two_pass_out).unwrap()).len(), 3000);

    let mut reader = InputReader::from_read(Box::new(std::io::Cursor::new(gz)), 1).unwrap();
    let mut stream_out = Vec::new();
    run_streaming(&mut reader, &mut stream_out, &cfg).unwrap();
    assert_eq!(data_ids(&String::from_utf8(stream_out).unwrap()).len(), 3000);

    let _ = fs::remove_file(&gz_path);
}

#[test]
fn line_spanning_256k_buffer_and_no_trailing_newline() {
    // Line > 320 KiB spans across the 256 KiB buffer boundary, plus final line has no trailing '\n'.
    let mut vcf = String::from(VCF_HEADER);
    let huge_gt = "0|0\t".repeat(80_000);
    vcf.push_str(&format!(
        "chr1\t100\thuge_big\t{}\tC\t60\tPASS\tLV=0\tGT\t{huge_gt}1|1\n",
        "A".repeat(200)
    ));
    vcf.push_str("chr1\t120\tchild_no_nl\tA\tG\t60\tPASS\tLV=1;PS=huge_big\tGT\t0|0\t1|1");

    let cfg = FilterConfig {
        max_level: 0,
        max_ref_length: 100,
        ..Default::default()
    };

    // Plain two-pass and streaming
    assert_eq!(data_ids(&run_two_pass_str(&vcf, &cfg)), vec!["child_no_nl"]);
    assert_eq!(data_ids(&run_streaming_str(&vcf, &cfg)), vec!["child_no_nl"]);

    // Gzip two-pass and streaming
    let gz = sirocco::compress(Format::Gzip, Level::DEFAULT, vcf.as_bytes());
    let gz_path = temp_path("huge_line.vcf.gz");
    fs::write(&gz_path, &gz).unwrap();
    let mut two_pass_out = Vec::new();
    run_two_pass(&gz_path, &mut two_pass_out, &cfg).unwrap();
    assert_eq!(
        data_ids(&String::from_utf8(two_pass_out).unwrap()),
        vec!["child_no_nl"]
    );
    let mut reader = InputReader::from_read(Box::new(std::io::Cursor::new(gz)), 1).unwrap();
    let mut stream_out = Vec::new();
    run_streaming(&mut reader, &mut stream_out, &cfg).unwrap();
    assert_eq!(
        data_ids(&String::from_utf8(stream_out).unwrap()),
        vec!["child_no_nl"]
    );
    let _ = fs::remove_file(&gz_path);
}

fn make_bgzf_block(raw: &[u8]) -> Vec<u8> {
    let gz = sirocco::compress(Format::Gzip, Level::DEFAULT, raw);
    let total_len = gz.len() + 8;
    let bsize = u16::try_from(total_len - 1).unwrap();
    let mut out = Vec::with_capacity(total_len);
    out.extend_from_slice(&gz[..10]);
    out[3] = 0x04; // FEXTRA
    out.extend_from_slice(&6u16.to_le_bytes()); // XLEN = 6
    out.extend_from_slice(b"BC");
    out.extend_from_slice(&2u16.to_le_bytes()); // SLEN = 2
    out.extend_from_slice(&bsize.to_le_bytes());
    out.extend_from_slice(&gz[10..]);
    out
}

#[test]
fn parallel_bgzf_matches_sequential_across_batches_and_empty_blocks() {
    let mut vcf = String::from(VCF_HEADER);
    for i in 0..800u64 {
        let pos = (i + 1) * 10;
        if i % 40 == 0 {
            vcf.push_str(&make_record(
                "chr1",
                pos,
                &format!("big_{i}"),
                &"A".repeat(200),
                "C",
                "LV=0",
            ));
        } else if i % 40 == 1 {
            let parent = i - 1;
            vcf.push_str(&make_record(
                "chr1",
                pos,
                &format!("child_{i}"),
                "A",
                "G",
                &format!("LV=1;PS=big_{parent}"),
            ));
        } else {
            vcf.push_str(&make_record("chr1", pos, &format!("top_{i}"), "A", "G", "LV=0"));
        }
    }

    // Slice into >20 BGZF blocks (~2 KiB each, intentionally splitting mid-line across blocks/batches),
    // insert a mid-stream empty BGZF block, and end with the 28-byte BGZF EOF block.
    let raw = vcf.as_bytes();
    let mut bgzf = Vec::new();
    let mut chunk_idx = 0usize;
    for chunk in raw.chunks(2000) {
        bgzf.extend_from_slice(&make_bgzf_block(chunk));
        if chunk_idx == 10 {
            bgzf.extend_from_slice(&make_bgzf_block(b""));
        }
        chunk_idx += 1;
    }
    bgzf.extend_from_slice(&make_bgzf_block(b""));
    assert!(chunk_idx > 20);

    let bgzf_path = temp_path("parallel.vcf.gz");
    fs::write(&bgzf_path, &bgzf).unwrap();

    let expected = run_two_pass_str(
        &vcf,
        &FilterConfig {
            max_level: 0,
            max_ref_length: 100,
            ..Default::default()
        },
    );

    for threads in [1usize, 2, 4] {
        let cfg = FilterConfig {
            max_level: 0,
            max_ref_length: 100,
            threads,
            ..Default::default()
        };

        let mut two_pass_out = Vec::new();
        run_two_pass(&bgzf_path, &mut two_pass_out, &cfg).unwrap();
        assert_eq!(String::from_utf8(two_pass_out).unwrap(), expected);

        let mut reader = InputReader::from_path(&bgzf_path, threads).unwrap();
        let mut stream_out = Vec::new();
        run_streaming(&mut reader, &mut stream_out, &cfg).unwrap();
        assert_eq!(String::from_utf8(stream_out).unwrap(), expected);
    }

    // Verify CLI -t 4 flag works end-to-end
    let bin = env!("CARGO_BIN_EXE_vcfbub");
    let cli_out = Command::new(bin)
        .args(["-t", "4", "-l", "0", "-r", "100", bgzf_path.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(cli_out.status.success());
    assert_eq!(
        data_ids(&String::from_utf8(cli_out.stdout).unwrap()),
        data_ids(&expected)
    );

    let _ = fs::remove_file(&bgzf_path);
}

#[test]
fn trimmed_parent_ref_still_promotes_trailing_child() {
    // Regression from HPRC v2.1 chrY: suffix trimming can shorten parent.REF so a
    // legitimate nested child's POS sits past parent.pos + parent.ref_len.
    let mut vcf = String::from(VCF_HEADER);
    vcf.push_str(&make_record("chrY", 1000, "parent_trimmed", &"A".repeat(100), "C", "LV=0"));
    vcf.push_str(&make_record("chrY", 1150, "trailing_child", "A", "G", "LV=1;PS=parent_trimmed"));
    // Also verify keep_childless treats parent_trimmed as having a child (so parent is still popped).
    vcf.push_str(&make_record("chrY", 5000, "true_leaf", &"A".repeat(100), "C", "LV=0"));

    let cfg = FilterConfig {
        max_level: 0,
        max_ref_length: 50,
        ..Default::default()
    };
    assert_eq!(data_ids(&run_two_pass_str(&vcf, &cfg)), vec!["trailing_child"]);
    assert_eq!(data_ids(&run_streaming_str(&vcf, &cfg)), vec!["trailing_child"]);

    let cfg_kc = FilterConfig {
        keep_childless: true,
        ..cfg
    };
    assert_eq!(
        data_ids(&run_two_pass_str(&vcf, &cfg_kc)),
        vec!["trailing_child", "true_leaf"]
    );
}

#[test]
fn multi_chunk_bgzf_monster_line_in_two_pass_and_streaming() {
    // >5 MiB line across dozens of BGZF blocks exercises StreamingRecordParser,
    // PassThroughKeep, SkipToNewline, and streaming oversized handoff.
    let mut vcf = String::from(VCF_HEADER);
    let big_at_keep = format!("AT={};LV=0", ">1>2".repeat(650_000));
    vcf.push_str(&make_record("chr1", 100, "keep_monster", "AC", "AT", &big_at_keep));
    let big_at_pop = format!("AT={};LV=0", ">3>4".repeat(650_000));
    vcf.push_str(&make_record("chr1", 200, "pop_monster", &"A".repeat(200), "C", &big_at_pop));
    vcf.push_str(&make_record("chr1", 220, "child_of_pop", "A", "G", "LV=1;PS=pop_monster"));

    let mut bgzf = Vec::new();
    for chunk in vcf.as_bytes().chunks(48 * 1024) {
        bgzf.extend_from_slice(&make_bgzf_block(chunk));
    }
    bgzf.extend_from_slice(&make_bgzf_block(b""));
    let path = temp_path("monster_5mb.vcf.gz");
    fs::write(&path, &bgzf).unwrap();

    for threads in [1usize, 4] {
        let cfg = FilterConfig {
            max_level: 0,
            max_ref_length: 100,
            threads,
            ..Default::default()
        };
        let mut two_pass_out = Vec::new();
        run_two_pass(&path, &mut two_pass_out, &cfg).unwrap();
        assert_eq!(
            data_ids(&String::from_utf8(two_pass_out).unwrap()),
            vec!["keep_monster", "child_of_pop"]
        );

        let mut reader = InputReader::from_path(&path, threads).unwrap();
        let mut stream_out = Vec::new();
        run_streaming(&mut reader, &mut stream_out, &cfg).unwrap();
        assert_eq!(
            data_ids(&String::from_utf8(stream_out).unwrap()),
            vec!["keep_monster", "child_of_pop"]
        );
    }

    let _ = fs::remove_file(&path);
}

#[test]
fn max_alleles_and_max_total_alt_length_pop_complex_bubbles() {
    let mut vcf = String::from(VCF_HEADER);
    // 4 ALTs -> popped by max_alleles=3, promoting nested child
    vcf.push_str(&make_record("chr1", 100, "tangle", "A", "C,G,T,AA", "LV=0"));
    vcf.push_str(&make_record("chr1", 110, "tangle_child", "A", "G", "LV=1;PS=tangle"));
    // 2 ALTs totaling 15 bp -> kept by max_alleles=3, popped by max_total_alt_length=10
    vcf.push_str(&make_record("chr1", 200, "two_mid", "A", "CCCCCCCC,GGGGGGG", "LV=0"));
    vcf.push_str(&make_record("chr1", 210, "mid_child", "A", "T", "LV=1;PS=two_mid"));
    // Small 2-ALT site -> always kept
    vcf.push_str(&make_record("chr1", 300, "small", "A", "C,G", "LV=0"));

    let cfg_alleles = FilterConfig {
        max_level: 0,
        max_alleles: 3,
        ..Default::default()
    };
    let out_alleles = run_two_pass_str(&vcf, &cfg_alleles);
    assert_eq!(data_ids(&out_alleles), vec!["tangle_child", "two_mid", "small"]);
    assert_eq!(run_streaming_str(&vcf, &cfg_alleles), out_alleles);

    let cfg_total = FilterConfig {
        max_level: 0,
        max_total_alt_length: 10,
        ..Default::default()
    };
    let out_total = run_two_pass_str(&vcf, &cfg_total);
    assert_eq!(data_ids(&out_total), vec!["tangle", "mid_child", "small"]);
    assert_eq!(run_streaming_str(&vcf, &cfg_total), out_total);
}

#[test]
fn strip_info_drops_at_header_and_tags() {
    let hdr = String::from(
        "##fileformat=VCFv4.2\n\
         ##INFO=<ID=AT,Number=R,Type=String,Description=\"Allele traversal\">\n\
         ##INFO=<ID=LV,Number=1,Type=Integer,Description=\"Level\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
    );
    let mut vcf = hdr;
    vcf.push_str("chr1\t10\ts1\tA\tC\t60\tPASS\tAT=>1>2;LV=0\tGT\t0|1\n");
    vcf.push_str("chr1\t20\ts2\tA\tG\t60\tPASS\tLV=0;AT=>3>4\tGT\t1|1\n");
    vcf.push_str("chr1\t30\ts3\tA\tT\t60\tPASS\tAT=>5>6\tGT\t0|0\n");

    let cfg = FilterConfig {
        max_level: 0,
        strip_info: vec![Box::from(&b"AT"[..])],
        ..Default::default()
    };
    let out_2p = run_two_pass_str(&vcf, &cfg);
    let out_st = run_streaming_str(&vcf, &cfg);
    assert_eq!(out_2p, out_st);
    assert!(!out_2p.contains("##INFO=<ID=AT"));
    assert!(out_2p.contains("##INFO=<ID=LV"));
    let data: Vec<&str> = out_2p.lines().filter(|l| !l.starts_with('#')).collect();
    assert_eq!(data[0].split('\t').nth(7).unwrap(), "LV=0");
    assert_eq!(data[1].split('\t').nth(7).unwrap(), "LV=0");
    assert_eq!(data[2].split('\t').nth(7).unwrap(), ".");
}

#[test]
fn filter_ac0_and_trim_unused_alleles_remap_gt_and_avoid_phantom_pop() {
    let hdr = "\
##fileformat=VCFv4.2
##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count\">
##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele freq\">
##INFO=<ID=AT,Number=R,Type=String,Description=\"Traversal\">
##INFO=<ID=LV,Number=1,Type=Integer,Description=\"Level\">
##INFO=<ID=PS,Number=1,Type=String,Description=\"Parent\">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2
";
    let mut vcf = String::from(hdr);
    // All AC=0 -> dropped cleanly
    vcf.push_str("chr1\t10\tall_zero\tA\tC,G\t60\tPASS\tAC=0,0;AF=0,0;AT=>1,>2,>3;LV=0\tGT\t0|0\t.|.\n");
    // Partial AC=0 where unused ALT #1 is huge (200bp) -> trimmed to called ALT #2 (C), NOT popped under -a 50!
    let huge = "T".repeat(200);
    vcf.push_str(&format!(
        "chr1\t20\tphantom\tA\t{huge},C\t60\tPASS\tAC=0,2;AF=0,1;AT=>r,>huge,>c;LV=0\tGT:GQ\t0|2:99\t2/.:50\n"
    ));
    // Child of phantom -> must stay dropped since phantom was kept!
    vcf.push_str("chr1\t25\tphantom_child\tA\tG\t60\tPASS\tAC=1;AF=0.5;AT=>a,>b;LV=1;PS=phantom\tGT\t0|1\t0|0\n");
    // Popped oversized parent whose AC=0 child must stay dropped (not re-promoted in Pass 2)!
    vcf.push_str(&format!("chr1\t50\tbig_pop\t{}\tC\t60\tPASS\tAC=1;AF=0.5;AT=>r,>c;LV=0\tGT\t0|1\t0|0\n", "A".repeat(80)));
    vcf.push_str("chr1\t55\tdead_child_in_pop\tA\tG\t60\tPASS\tAC=0;AF=0;AT=>a,>b;LV=1;PS=big_pop\tGT\t0|0\t.|.\n");

    let cfg = FilterConfig {
        max_level: 0,
        max_allele_length: 50,
        filter_ac0: true,
        trim_unused_alleles: true,
        ..Default::default()
    };
    let out_2p = run_two_pass_str(&vcf, &cfg);
    let out_st = run_streaming_str(&vcf, &cfg);
    assert_eq!(out_2p, out_st);
    assert_eq!(data_ids(&out_2p), vec!["phantom"]);
    let row: Vec<&str> = out_2p
        .lines()
        .find(|l| !l.starts_with('#'))
        .unwrap()
        .split('\t')
        .collect();
    assert_eq!(row[4], "C");
    assert_eq!(row[7], "AC=2;AF=1;AT=>r,>c;LV=0");
    assert_eq!(row[9], "0|1:99");
    assert_eq!(row[10], "1/.:50");
}

#[test]
fn recursive_keep_childless_ignores_ac0_dropped_children() {
    let mut vcf = String::from(VCF_HEADER);
    // Oversized parent whose ONLY child has AC=0 (dropped) -> parent has no surviving descendants -> keep parent!
    vcf.push_str(&make_record("chr1", 100, "parent_kept", &"A".repeat(100), "C", "AC=1;LV=0"));
    vcf.push_str(&make_record("chr1", 110, "dead_child", "A", "G", "AC=0;LV=1;PS=parent_kept"));
    // Oversized parent with surviving child -> popped, child kept!
    vcf.push_str(&make_record("chr1", 300, "parent_popped", &"A".repeat(100), "C", "AC=1;LV=0"));
    vcf.push_str(&make_record("chr1", 310, "live_child", "A", "G", "AC=1;LV=1;PS=parent_popped"));

    let cfg = FilterConfig {
        max_level: 0,
        max_ref_length: 20,
        keep_childless: true,
        filter_ac0: true,
        ..Default::default()
    };
    let out = run_two_pass_str(&vcf, &cfg);
    assert_eq!(data_ids(&out), vec!["parent_kept", "live_child"]);
}

#[test]
fn popped_bed_and_bgzip_cli_roundtrip_and_stats() {
    let bin = env!("CARGO_BIN_EXE_vcfbub");
    let mut vcf = String::from(VCF_HEADER);
    vcf.push_str(&make_record("chr1", 100, "big1", &"A".repeat(100), "C", "LV=0"));
    vcf.push_str(&make_record("chr1", 110, "ch1", "A", "G", "LV=1;PS=big1"));
    vcf.push_str(&make_record("chr1", 120, "ch2", "C", "T", "LV=1;PS=big1"));
    vcf.push_str(&make_record("chr1", 500, "keep1", "A", "C", "LV=0"));

    let in_path = temp_path("bgz_in.vcf");
    let out_gz = temp_path("bgz_out.vcf.gz");
    let bed_path = temp_path("popped.bed");
    fs::write(&in_path, &vcf).unwrap();

    // Auto-BGZF via .gz extension + -t 4 + --popped-bed + --stats
    let res = Command::new(bin)
        .args([
            "-t",
            "4",
            "-l",
            "0",
            "-r",
            "20",
            "--popped-bed",
            bed_path.to_str().unwrap(),
            "--stats",
            "-i",
            in_path.to_str().unwrap(),
            "-o",
            out_gz.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(res.status.success());
    let stderr = String::from_utf8(res.stderr).unwrap();
    assert!(stderr.contains("[vcfbub::stats]"));
    assert!(stderr.contains("[vcfbub::stats::json]"));

    let bed = fs::read_to_string(&bed_path).unwrap();
    assert!(bed.contains("chr1\t99\t199\tbig1\t0\tref\t2"));

    // Read generated BGZF back through InputReader::from_path(..., 4)
    let mut reader = InputReader::from_path(&out_gz, 4).unwrap();
    assert!(matches!(reader, InputReader::Bgzf { .. }));
    let mut decompressed = Vec::new();
    reader
        .for_each_chunk(|c| {
            decompressed.extend_from_slice(c);
            Ok(())
        })
        .unwrap();
    let txt = String::from_utf8(decompressed).unwrap();
    assert_eq!(data_ids(&txt), vec!["ch1", "ch2", "keep1"]);

    let _ = fs::remove_file(&in_path);
    let _ = fs::remove_file(&out_gz);
    let _ = fs::remove_file(&bed_path);
}
