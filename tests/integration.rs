use std::fs;
use std::io::{self, Read, Write};
use std::path::PathBuf;
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicUsize, Ordering};

use sirocco::Format;
use sirocco::deflate::Level;

use vcfbub::bcf::{BcfHeaderIds, parse_bcf_header_ids};
use vcfbub::bgzf_writer::BgzfWriter;
use vcfbub::filter::{FilterConfig, run_streaming, run_two_pass};
use vcfbub::gzip::InputReader;

static TEST_COUNTER: AtomicUsize = AtomicUsize::new(0);

fn temp_path(name: &str) -> PathBuf {
    let id = TEST_COUNTER.fetch_add(1, Ordering::Relaxed);
    let mut p = std::env::temp_dir();
    p.push(format!("vcfbub_pr2_{}_{}_{}", std::process::id(), id, name));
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

fn run_streaming_str(vcf: &str, config: &FilterConfig) -> String {
    let path = temp_path("stream.vcf");
    fs::write(&path, vcf).unwrap();
    let mut reader = InputReader::from_path(&path, config.threads).unwrap();
    let mut out = Vec::new();
    run_streaming(&mut reader, &mut out, config).unwrap();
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

    let cfg_r = FilterConfig {
        max_level: 0,
        max_ref_length: 10,
        ..Default::default()
    };
    let out_r = run_two_pass_str(&vcf, &cfg_r);
    assert!(out_r.starts_with(&expected_header()));
    assert_eq!(data_ids(&out_r), vec!["child_ref", "long_alt", "small"]);
    assert_eq!(run_streaming_str(&vcf, &cfg_r), out_r);

    let cfg_a = FilterConfig {
        max_level: 0,
        max_allele_length: 10,
        ..Default::default()
    };
    let out_a = run_two_pass_str(&vcf, &cfg_a);
    assert_eq!(data_ids(&out_a), vec!["child_ref", "small"]);
    assert_eq!(run_streaming_str(&vcf, &cfg_a), out_a);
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
fn multi_member_gzip_and_parallel_bgzf_match_two_pass_and_streaming() {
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

    let cfg1 = FilterConfig {
        max_level: 0,
        max_ref_length: 100,
        threads: 1,
        ..Default::default()
    };
    let cfg4 = FilterConfig { threads: 4, ..cfg1 };
    let expected = run_two_pass_str(&vcf, &cfg1);
    assert_eq!(run_streaming_str(&vcf, &cfg1), expected);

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
    run_two_pass(&gz_path, &mut out_gz, &cfg4).unwrap();
    assert_eq!(String::from_utf8(out_gz).unwrap(), expected);
    let _ = fs::remove_file(&gz_path);

    // BGZF blocks + mid-stream empty block + EOF block with 1 and 4 threads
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

    for cfg in [&cfg1, &cfg4] {
        let mut out_2p = Vec::new();
        run_two_pass(&bgzf_path, &mut out_2p, cfg).unwrap();
        assert_eq!(String::from_utf8(out_2p).unwrap(), expected);

        let mut reader = InputReader::from_path(&bgzf_path, cfg.threads).unwrap();
        let mut out_st = Vec::new();
        run_streaming(&mut reader, &mut out_st, cfg).unwrap();
        assert_eq!(String::from_utf8(out_st).unwrap(), expected);
    }

    let _ = fs::remove_file(&bgzf_path);
}

#[test]
fn large_buffer_boundary_monster_line_and_no_trailing_newline() {
    let mut vcf = String::from(VCF_HEADER);
    let huge_at = format!("LV=0;AT={}", ">1>2".repeat(2_300_000));
    vcf.push_str(&make_record("chr1", 100, "monster", &"A".repeat(200), "C", &huge_at));
    vcf.push_str("chr1\t120\tchild_no_nl\tA\tG\t60\tPASS\tLV=1;PS=monster\tGT\t0|0\t1|1");

    let cfg = FilterConfig {
        max_level: 0,
        max_ref_length: 100,
        threads: 4,
        ..Default::default()
    };
    assert_eq!(data_ids(&run_two_pass_str(&vcf, &cfg)), vec!["child_no_nl"]);
    assert_eq!(data_ids(&run_streaming_str(&vcf, &cfg)), vec!["child_no_nl"]);
}

#[test]
fn multi_chunk_bgzf_monster_line_in_two_pass_and_streaming() {
    let mut vcf = String::from(VCF_HEADER);
    let huge_at = format!("LV=0;AT={}", ">1>2".repeat(1_400_000));
    vcf.push_str(&make_record("chr1", 100, "monster", &"A".repeat(200), "C", &huge_at));
    vcf.push_str(&make_record("chr1", 110, "child", "A", "G", "LV=1;PS=monster"));
    vcf.push_str(&make_record("chr1", 200, "huge_kept", "A", "G", &huge_at));
    vcf.push_str(&make_record("chr1", 300, "huge_alt", "A", &"C".repeat(500), &huge_at));
    vcf.push_str(&make_record("chr1", 310, "child_alt", "A", "G", "LV=1;PS=huge_alt"));

    let mut bgzf = Vec::new();
    for chunk in vcf.as_bytes().chunks(60_000) {
        bgzf.extend_from_slice(&make_bgzf_block(chunk));
    }
    bgzf.extend_from_slice(&make_bgzf_block(b""));
    let bgzf_path = temp_path("multi_chunk.vcf.gz");
    fs::write(&bgzf_path, &bgzf).unwrap();

    for (max_ref, max_allele, expected) in [
        (100, usize::MAX, vec!["child", "huge_kept", "huge_alt"]),
        (usize::MAX, 100, vec!["child", "huge_kept", "child_alt"]),
    ] {
        let cfg = FilterConfig {
            max_level: 0,
            max_ref_length: max_ref,
            max_allele_length: max_allele,
            threads: 4,
            ..Default::default()
        };
        let mut out_2p = Vec::new();
        run_two_pass(&bgzf_path, &mut out_2p, &cfg).unwrap();
        let out_2p_str = String::from_utf8(out_2p).unwrap();
        assert_eq!(data_ids(&out_2p_str), expected);

        let mut reader = InputReader::from_path(&bgzf_path, cfg.threads).unwrap();
        let mut out_st = Vec::new();
        run_streaming(&mut reader, &mut out_st, &cfg).unwrap();
        assert_eq!(String::from_utf8(out_st).unwrap(), out_2p_str);
    }

    let _ = fs::remove_file(&bgzf_path);
}

#[test]
fn cli_supports_positional_stdin_output_streaming_threads_and_exact_compat_output() {
    let bin = env!("CARGO_BIN_EXE_vcfbub");

    let mut vcf = String::from(VCF_HEADER);
    vcf.push_str(&make_record("chr1", 100, "big", &"A".repeat(100), "C", "LV=0"));
    vcf.push_str(&make_record("chr1", 110, "small_child", "A", "G", "LV=1;PS=big"));

    let in_path = temp_path("cli.vcf");
    let out_path = temp_path("cli_out.vcf");
    fs::write(&in_path, &vcf).unwrap();

    // Positional path + -o + -t 2 + -d keeps exact 0-based debug POS and no ##vcfbub_command
    let res = Command::new(bin)
        .args([
            in_path.to_str().unwrap(),
            "-l",
            "0",
            "-r",
            "20",
            "-t",
            "2",
            "-d",
            "-o",
            out_path.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(res.status.success());
    let file_out = fs::read_to_string(&out_path).unwrap();
    assert!(!file_out.contains("##vcfbub_command="));
    assert!(file_out.starts_with(&expected_header()));
    assert_eq!(data_ids(&file_out), vec!["small_child"]);
    assert_eq!(String::from_utf8(res.stderr).unwrap().trim(), "popped big 99");

    // Stdin (omitted path) with --streaming matches identically
    let mut child = Command::new(bin)
        .args(["-l", "0", "-r", "20", "--streaming"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(vcf.as_bytes()).unwrap();
    let stdin_res = child.wait_with_output().unwrap();
    assert!(stdin_res.status.success());
    assert_eq!(String::from_utf8(stdin_res.stdout).unwrap(), file_out);

    let _ = fs::remove_file(&in_path);
    let _ = fs::remove_file(&out_path);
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
fn rejects_corrupt_bcf_and_oversized_bgzf_blocks() {
    let cfg = FilterConfig::default();

    // Unsupported BCF version (1.1)
    let bcf_path = temp_path("in_v1.bcf");
    fs::write(&bcf_path, make_bgzf_block(b"BCF\x01\x01\x00\x00")).unwrap();
    let err = run_two_pass(&bcf_path, &mut Vec::new(), &cfg).unwrap_err();
    assert!(err.to_string().contains("unsupported BCF version"));
    let _ = fs::remove_file(&bcf_path);

    // Truncated BCF magic header
    let trunc_hdr = temp_path("trunc_hdr.bcf");
    fs::write(&trunc_hdr, b"BCF\x02").unwrap();
    let err = run_two_pass(&trunc_hdr, &mut Vec::new(), &cfg).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
    let _ = fs::remove_file(&trunc_hdr);

    // Valid BCF2.2 header followed by truncated record
    let hdr_text = b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\0";
    let mut trunc_rec = Vec::new();
    trunc_rec.extend_from_slice(b"BCF\x02\x02");
    trunc_rec.extend_from_slice(&(hdr_text.len() as u32).to_le_bytes());
    trunc_rec.extend_from_slice(hdr_text);
    trunc_rec.extend_from_slice(&24u32.to_le_bytes());
    trunc_rec.extend_from_slice(&0u32.to_le_bytes());
    trunc_rec.extend_from_slice(&[0u8; 10]);
    let trunc_rec_path = temp_path("trunc_rec.bcf");
    fs::write(&trunc_rec_path, trunc_rec).unwrap();
    let err = run_two_pass(&trunc_rec_path, &mut Vec::new(), &cfg).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
    let _ = fs::remove_file(&trunc_rec_path);

    // Cross-format rejections fail before creating -o output file
    let bin = env!("CARGO_BIN_EXE_vcfbub");
    let vcf_in = temp_path("cross.vcf");
    let bcf_in = temp_path("cross.bcf");
    let never_out = temp_path("never_cross.out");
    fs::write(&vcf_in, VCF_HEADER).unwrap();
    let mut valid_bcf = Vec::new();
    valid_bcf.extend_from_slice(b"BCF\x02\x02");
    valid_bcf.extend_from_slice(&(hdr_text.len() as u32).to_le_bytes());
    valid_bcf.extend_from_slice(hdr_text);
    fs::write(&bcf_in, valid_bcf).unwrap();

    for (inp, flag, expected_msg) in [
        (&vcf_in, "-Ob", "cannot write BCF output from VCF input"),
        (&vcf_in, "-Ou", "cannot write BCF output from VCF input"),
        (&bcf_in, "-Ov", "cannot write VCF output from BCF input"),
        (&bcf_in, "-Oz", "cannot write VCF output from BCF input"),
    ] {
        let res = Command::new(bin)
            .args(["-i", inp.to_str().unwrap(), flag, "-o", never_out.to_str().unwrap()])
            .output()
            .unwrap();
        assert!(!res.status.success());
        assert!(
            String::from_utf8(res.stderr).unwrap().contains(expected_msg),
            "unexpected stderr for {flag}"
        );
        assert!(!never_out.exists(), "{flag} should not create output file");
    }
    let _ = fs::remove_file(&vcf_in);
    let _ = fs::remove_file(&bcf_in);

    // Oversized BGZF block (> 65536 bytes)
    let mut block = make_bgzf_block(VCF_HEADER.as_bytes());
    let n = block.len();
    block[n - 4..].copy_from_slice(&70000u32.to_le_bytes());
    let big_path = temp_path("big_isize.vcf.gz");
    fs::write(&big_path, block).unwrap();
    let err = run_two_pass(&big_path, &mut Vec::new(), &cfg).unwrap_err();
    assert!(err.to_string().contains("more than 65536"));
    let _ = fs::remove_file(&big_path);
}

#[test]
fn streaming_matches_two_pass_on_repeated_ids_and_warns_on_late_parents() {
    let cfg = FilterConfig {
        max_level: 0,
        max_ref_length: 10,
        ..Default::default()
    };
    // The same snarl ID twice: once popped, once a child of a popped snarl.
    let mut vcf = String::from(VCF_HEADER);
    vcf.push_str(&make_record("chr1", 100, "P", &"A".repeat(20), "C", "LV=0"));
    vcf.push_str(&make_record("chr1", 150, "DUP", &"A".repeat(20), "C", "LV=1;PS=Q"));
    vcf.push_str(&make_record("chr1", 300, "DUP", "A", "G", "LV=1;PS=P"));
    vcf.push_str(&make_record("chr1", 400, "C2", "A", "G", "LV=1;PS=P"));
    let two_pass = run_two_pass_str(&vcf, &cfg);
    assert_eq!(data_ids(&two_pass), vec!["C2"]);
    assert_eq!(run_streaming_str(&vcf, &cfg), two_pass);

    // A child before its popped parent: streaming drops it and says so on stderr.
    let mut late = String::from(VCF_HEADER);
    late.push_str(&make_record("chr1", 100, "child", "A", "G", "LV=1;PS=parent"));
    late.push_str(&make_record("chr1", 100, "parent", &"A".repeat(20), "C", "LV=0"));
    assert_eq!(data_ids(&run_two_pass_str(&late, &cfg)), vec!["child"]);
    let mut child = Command::new(env!("CARGO_BIN_EXE_vcfbub"))
        .args(["-l", "0", "-r", "10"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(late.as_bytes()).unwrap();
    let res = child.wait_with_output().unwrap();
    assert!(res.status.success());
    assert!(data_ids(&String::from_utf8(res.stdout).unwrap()).is_empty());
    assert!(String::from_utf8(res.stderr).unwrap().contains("1 popped snarl IDs came after"));
}

#[test]
fn refuses_output_file_that_is_the_input_file() {
    let path = temp_path("same.vcf");
    fs::write(&path, VCF_HEADER).unwrap();
    let p = path.to_str().unwrap();
    let res = Command::new(env!("CARGO_BIN_EXE_vcfbub"))
        .args(["-i", p, "-o", p])
        .output()
        .unwrap();
    assert!(!res.status.success());
    assert!(String::from_utf8(res.stderr).unwrap().contains("output file is the input file"));
    assert_eq!(fs::read_to_string(&path).unwrap(), VCF_HEADER);

    // A hard link to the input is the input too.
    let link = temp_path("same_link.vcf");
    fs::hard_link(&path, &link).unwrap();
    let res = Command::new(env!("CARGO_BIN_EXE_vcfbub"))
        .args(["-i", link.to_str().unwrap(), "-o", p])
        .output()
        .unwrap();
    assert!(!res.status.success());
    assert_eq!(fs::read_to_string(&path).unwrap(), VCF_HEADER);
    let _ = fs::remove_file(&link);
    let _ = fs::remove_file(&path);

    // A missing input fails before -o creates the output file.
    let missing = temp_path("missing.vcf");
    let out = temp_path("never_created.vcf");
    let res = Command::new(env!("CARGO_BIN_EXE_vcfbub"))
        .args(["-i", missing.to_str().unwrap(), "-o", out.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(!res.status.success());
    assert!(String::from_utf8(res.stderr).unwrap().contains("cannot open input"));
    assert!(!out.exists());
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

fn bcf_push_int_scalar(out: &mut Vec<u8>, v: i64) {
    if let Ok(x) = i8::try_from(v)
        && x > i8::MIN + 1
    {
        out.push((1 << 4) | 1);
        out.push(x as u8);
    } else if let Ok(x) = i16::try_from(v)
        && x > i16::MIN + 1
    {
        out.push((1 << 4) | 2);
        out.extend_from_slice(&x.to_le_bytes());
    } else if let Ok(x) = i32::try_from(v)
        && x > i32::MIN + 1
    {
        out.push((1 << 4) | 3);
        out.extend_from_slice(&x.to_le_bytes());
    } else {
        out.push((1 << 4) | 4);
        out.extend_from_slice(&v.to_le_bytes());
    }
}

fn bcf_push_typed_str(out: &mut Vec<u8>, s: &[u8]) {
    if s.len() < 15 {
        out.push(((s.len() as u8) << 4) | 7);
    } else {
        out.push((15 << 4) | 7);
        bcf_push_int_scalar(out, s.len() as i64);
    }
    out.extend_from_slice(s);
}

enum BcfInfoVal<'a> {
    Null,
    EmptyInt8,
    Int8(i8),
    Int16(i16),
    Int32(i32),
    Int64(i64),
    Str(&'a [u8]),
}

fn make_bcf_record(
    pos_0based: i32,
    id: &[u8],
    alleles: &[&[u8]],
    info: &[(u32, BcfInfoVal<'_>)],
    indiv: &[u8],
) -> Vec<u8> {
    let mut shared = Vec::new();
    shared.extend_from_slice(&0i32.to_le_bytes()); // chrom
    shared.extend_from_slice(&pos_0based.to_le_bytes());
    shared.extend_from_slice(&(alleles[0].len() as i32).to_le_bytes()); // rlen
    shared.extend_from_slice(&0x7f80_0001u32.to_le_bytes()); // missing QUAL
    shared.extend_from_slice(&(info.len() as u16).to_le_bytes());
    shared.extend_from_slice(&(alleles.len() as u16).to_le_bytes());
    let n_fmt_sample = if indiv.is_empty() { 0u32 } else { (1u32 << 24) | 1u32 };
    shared.extend_from_slice(&n_fmt_sample.to_le_bytes());

    bcf_push_typed_str(&mut shared, id);
    for a in alleles {
        bcf_push_typed_str(&mut shared, a);
    }
    shared.push(0x00); // FILTER (empty)
    for (key, val) in info {
        bcf_push_int_scalar(&mut shared, *key as i64);
        match val {
            BcfInfoVal::Null => shared.push(0x00),
            BcfInfoVal::EmptyInt8 => shared.push(0x01), // count=0, type=INT8
            BcfInfoVal::Int8(x) => {
                shared.push((1 << 4) | 1);
                shared.push(*x as u8);
            }
            BcfInfoVal::Int16(x) => {
                shared.push((1 << 4) | 2);
                shared.extend_from_slice(&x.to_le_bytes());
            }
            BcfInfoVal::Int32(x) => {
                shared.push((1 << 4) | 3);
                shared.extend_from_slice(&x.to_le_bytes());
            }
            BcfInfoVal::Int64(x) => {
                shared.push((1 << 4) | 4);
                shared.extend_from_slice(&x.to_le_bytes());
            }
            BcfInfoVal::Str(s) => bcf_push_typed_str(&mut shared, s),
        }
    }

    let mut rec = Vec::with_capacity(8 + shared.len() + indiv.len());
    rec.extend_from_slice(&(shared.len() as u32).to_le_bytes());
    rec.extend_from_slice(&(indiv.len() as u32).to_le_bytes());
    rec.extend_from_slice(&shared);
    rec.extend_from_slice(indiv);
    rec
}

fn make_bcf_stream(header_text: &str, records: &[Vec<u8>]) -> Vec<u8> {
    let mut hdr_bytes = header_text.as_bytes().to_vec();
    hdr_bytes.push(0);
    let mut out = Vec::new();
    out.extend_from_slice(b"BCF\x02\x02");
    out.extend_from_slice(&(hdr_bytes.len() as u32).to_le_bytes());
    out.extend_from_slice(&hdr_bytes);
    for r in records {
        out.extend_from_slice(r);
    }
    out
}

fn parse_bcf_record_ids(raw_bcf: &[u8]) -> Vec<String> {
    assert!(raw_bcf.starts_with(b"BCF\x02\x02") || raw_bcf.starts_with(b"BCF\x02\x01"));
    let l_text = u32::from_le_bytes(raw_bcf[5..9].try_into().unwrap()) as usize;
    let mut off = 9 + l_text;
    let mut ids = Vec::new();
    while off < raw_bcf.len() {
        let l_shared = u32::from_le_bytes(raw_bcf[off..off + 4].try_into().unwrap()) as usize;
        let l_indiv = u32::from_le_bytes(raw_bcf[off + 4..off + 8].try_into().unwrap()) as usize;
        let shared = &raw_bcf[off + 8..off + 8 + l_shared];
        let desc = shared[24];
        assert_eq!(desc & 0x0f, 7);
        let mut cur = 25;
        let mut len = (desc >> 4) as usize;
        if len == 15 {
            let ldesc = shared[cur];
            cur += 1;
            len = match ldesc & 0x0f {
                1 => {
                    let v = shared[cur] as usize;
                    cur += 1;
                    v
                }
                2 => {
                    let v = u16::from_le_bytes([shared[cur], shared[cur + 1]]) as usize;
                    cur += 2;
                    v
                }
                _ => panic!("unexpected id len type"),
            };
        }
        let id = &shared[cur..cur + len];
        ids.push(if id.is_empty() {
            ".".to_string()
        } else {
            String::from_utf8(id.to_vec()).unwrap()
        });
        off += 8 + l_shared + l_indiv;
    }
    ids
}

struct TinyChunkReader<'a> {
    data: &'a [u8],
    pos: usize,
    step: usize,
}

impl Read for TinyChunkReader<'_> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let end = (self.pos + self.step).min(self.data.len()).min(self.pos + buf.len());
        let n = end - self.pos;
        buf[..n].copy_from_slice(&self.data[self.pos..end]);
        self.pos = end;
        Ok(n)
    }
}

fn bcftools_available() -> bool {
    Command::new("bcftools")
        .arg("--version")
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .status()
        .is_ok_and(|s| s.success())
}

fn bcftools_to_vcf_body(bytes: &[u8]) -> String {
    let mut child = Command::new("bcftools")
        .args(["view", "-H", "--no-version"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(bytes).unwrap();
    let out = child.wait_with_output().unwrap();
    assert!(
        out.status.success(),
        "bcftools view failed: {}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout).unwrap()
}

#[test]
fn bcf_header_ids_without_idx_and_quoted_fields() {
    let hdr = concat!(
        "##fileformat=VCFv4.2\n",
        "##INFO=<Description=\"has ,ID=LV, and ,IDX=99, inside\",ID=FOO,Number=1,Type=String>\n",
        "##contig=<ID=chr1,length=1000,IDX=0>\n",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
        "##FILTER=<ID=PASS,Description=\"All filters passed\">\n",
        "##INFO=<ID=LV,Number=1,Type=Integer,Description=\"Level\">\n",
        "##FILTER=<ID=LOWQ,Description=\"Low quality\">\n",
        "##INFO=<ID=PS,Number=1,Type=String,Description=\"Parent\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n\0",
    );
    // PASS=0 (pre-seeded), FOO=1, GT=2, LV=3, LOWQ=4, PS=5.
    assert_eq!(
        parse_bcf_header_ids(hdr.as_bytes()),
        BcfHeaderIds {
            lv_id: Some(3),
            ps_id: Some(5),
        }
    );

    // Explicit IDX overrides sequential assignment.
    let hdr_idx = concat!(
        "##FILTER=<ID=PASS,Description=\"ok\",IDX=0>\n",
        "##INFO=<ID=LV,Number=1,Type=Integer,Description=\"Level\",IDX=7>\n",
        "##INFO=<ID=PS,Number=1,Type=String,Description=\"Parent\",IDX=8>\n\0",
    );
    assert_eq!(
        parse_bcf_header_ids(hdr_idx.as_bytes()),
        BcfHeaderIds {
            lv_id: Some(7),
            ps_id: Some(8),
        }
    );
}

#[test]
fn bcf_native_missing_sentinels_long_alleles_chunk_boundaries_and_headers_without_idx() {
    // PASS=0, LV=1, PS=2, AT=3 (no IDX= in header).
    let hdr = concat!(
        "##fileformat=VCFv4.2\n",
        "##contig=<ID=chr1,length=100000>\n",
        "##INFO=<ID=LV,Number=1,Type=Integer,Description=\"Level\">\n",
        "##INFO=<ID=PS,Number=1,Type=String,Description=\"Parent\">\n",
        "##INFO=<ID=AT,Number=R,Type=String,Description=\"Allele traversal\">\n",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n",
    );
    let long_ref_200 = vec![b'A'; 200];
    let long_alt_50 = vec![b'C'; 50];
    let records = vec![
        // Missing ID popped by REF length; rescues PS=. and PS=[0x07].
        make_bcf_record(99, b"", &[&long_ref_200, b"G"], &[(1, BcfInfoVal::Int8(0))], b"\x02\x01"),
        make_bcf_record(100, b"dot_str", &[b"A", b"G"], &[(1, BcfInfoVal::Int8(1)), (2, BcfInfoVal::Str(b"."))], b"\x02\x01"),
        make_bcf_record(101, b"dot_miss", &[b"A", b"G"], &[(1, BcfInfoVal::Int8(1)), (2, BcfInfoVal::Str(&[0x07]))], b"\x02\x01"),
        // Missing LV variants must all pass -l 0.
        make_bcf_record(102, b"lv_i8_miss", &[b"A", b"G"], &[(1, BcfInfoVal::Int8(i8::MIN))], b"\x02\x01"),
        make_bcf_record(103, b"lv_i16_miss", &[b"A", b"G"], &[(1, BcfInfoVal::Int16(i16::MIN))], b"\x02\x01"),
        make_bcf_record(104, b"lv_i32_miss", &[b"A", b"G"], &[(1, BcfInfoVal::Int32(i32::MIN))], b"\x02\x01"),
        make_bcf_record(105, b"lv_i64_miss", &[b"A", b"G"], &[(1, BcfInfoVal::Int64(i64::MIN))], b"\x02\x01"),
        make_bcf_record(106, b"lv_null", &[b"A", b"G"], &[(1, BcfInfoVal::Null)], b"\x02\x01"),
        make_bcf_record(107, b"lv_empty", &[b"A", b"G"], &[(1, BcfInfoVal::EmptyInt8)], b"\x02\x01"),
        // Long ALT (50 bp > 15 overflow descriptor) passes -r 20 but pops under -a 20.
        make_bcf_record(110, b"long_alt", &[b"A", &long_alt_50], &[(1, BcfInfoVal::Int8(0))], b"\x02\x01"),
        make_bcf_record(111, b"alt_child", &[b"A", b"G"], &[(1, BcfInfoVal::Int8(1)), (2, BcfInfoVal::Str(b"long_alt"))], b"\x02\x01"),
        // Out-of-order child before popped parent (tested via two-pass).
        make_bcf_record(200, b"ooo_child", &[b"A", b"G"], &[(1, BcfInfoVal::Int8(1)), (2, BcfInfoVal::Str(b"ooo_parent"))], b"\x02\x01"),
        make_bcf_record(200, b"ooo_parent", &[&long_ref_200, b"T"], &[(1, BcfInfoVal::Int8(0))], b"\x02\x01"),
        // Cascading pop s0 -> s1 -> s2.
        make_bcf_record(300, b"s0", &[&long_ref_200, b"G"], &[(1, BcfInfoVal::Int8(0))], b"\x02\x01"),
        make_bcf_record(301, b"s1", &[&long_alt_50, b"G"], &[(1, BcfInfoVal::Int8(1)), (2, BcfInfoVal::Str(b"s0"))], b"\x02\x01"),
        make_bcf_record(302, b"s2", &[b"A", b"G"], &[(1, BcfInfoVal::Int8(2)), (2, BcfInfoVal::Str(b"s1"))], b"\x02\x01"),
        // Deep dropped site.
        make_bcf_record(400, b"dropped", &[b"A", b"G"], &[(1, BcfInfoVal::Int8(2)), (2, BcfInfoVal::Str(b"nonexistent"))], b"\x02\x01"),
    ];
    let raw_bcf = make_bcf_stream(hdr, &records);
    let bcf_path = temp_path("native.bcf");
    fs::write(&bcf_path, &raw_bcf).unwrap();

    let cfg_r = FilterConfig {
        max_level: 0,
        max_ref_length: 20,
        threads: 4,
        ..Default::default()
    };
    let mut out_r = Vec::new();
    run_two_pass(&bcf_path, &mut out_r, &cfg_r).unwrap();
    assert_eq!(
        parse_bcf_record_ids(&out_r),
        vec![
            "dot_str",
            "dot_miss",
            "lv_i8_miss",
            "lv_i16_miss",
            "lv_i32_miss",
            "lv_i64_miss",
            "lv_null",
            "lv_empty",
            "long_alt",
            "ooo_child",
            "s2",
        ]
    );

    let cfg_a = FilterConfig {
        max_level: 0,
        max_allele_length: 20,
        threads: 1,
        ..Default::default()
    };
    let mut out_a = Vec::new();
    run_two_pass(&bcf_path, &mut out_a, &cfg_a).unwrap();
    assert_eq!(
        parse_bcf_record_ids(&out_a),
        vec![
            "dot_str",
            "dot_miss",
            "lv_i8_miss",
            "lv_i16_miss",
            "lv_i32_miss",
            "lv_i64_miss",
            "lv_null",
            "lv_empty",
            "alt_child",
            "ooo_child",
            "s2",
        ]
    );

    // Feed 3-byte chunks into streaming reader to exercise every header/record split path.
    let mut out_tiny = Vec::new();
    let mut reader = InputReader::from_read(
        Box::new(TinyChunkReader {
            data: &raw_bcf,
            pos: 0,
            step: 3,
        }),
        1,
    )
    .unwrap();
    run_streaming(&mut reader, &mut out_tiny, &cfg_a).unwrap();
    assert_eq!(
        parse_bcf_record_ids(&out_tiny),
        vec![
            "dot_str",
            "dot_miss",
            "lv_i8_miss",
            "lv_i16_miss",
            "lv_i32_miss",
            "lv_i64_miss",
            "lv_null",
            "lv_empty",
            "alt_child",
            "s2",
        ]
    );

    // Monster multi-MB INFO/AT record spanning many BGZF blocks.
    let huge_at = ">1>2".repeat(1_400_000);
    let monster_records = vec![
        make_bcf_record(100, b"monster", &[&long_ref_200, b"G"], &[(1, BcfInfoVal::Int8(0)), (3, BcfInfoVal::Str(huge_at.as_bytes()))], b"\x02\x01"),
        make_bcf_record(110, b"child", &[b"A", b"G"], &[(1, BcfInfoVal::Int8(1)), (2, BcfInfoVal::Str(b"monster"))], b"\x02\x01"),
        make_bcf_record(200, b"huge_kept", &[b"A", b"G"], &[(1, BcfInfoVal::Int8(0)), (3, BcfInfoVal::Str(huge_at.as_bytes()))], b"\x02\x01"),
    ];
    let monster_bgzf = make_bgzf_block(&make_bcf_stream(hdr, &monster_records));
    let monster_path = temp_path("monster.bcf");
    fs::write(&monster_path, &monster_bgzf).unwrap();
    let mut out_m2p = Vec::new();
    run_two_pass(&monster_path, &mut out_m2p, &cfg_r).unwrap();
    let mut m_reader = InputReader::from_path(&monster_path, 4).unwrap();
    let mut out_mst = Vec::new();
    run_streaming(&mut m_reader, &mut out_mst, &cfg_r).unwrap();
    assert_eq!(parse_bcf_record_ids(&out_m2p), vec!["child", "huge_kept"]);
    assert_eq!(out_mst, out_m2p);

    let _ = fs::remove_file(&bcf_path);
    let _ = fs::remove_file(&monster_path);
}

#[test]
fn bcf_cli_round_trip_matches_vcf_with_bcftools_and_bgzf_writer_levels() {
    if !bcftools_available() {
        eprintln!("skipping bcftools round-trip test (bcftools not installed)");
        return;
    }
    let bin = env!("CARGO_BIN_EXE_vcfbub");

    let mut vcf = String::from(
        "##fileformat=VCFv4.2\n\
         ##contig=<ID=chr1,length=100000>\n\
         ##INFO=<ID=LV,Number=1,Type=Integer,Description=\"Level in the snarl tree\">\n\
         ##INFO=<ID=PS,Number=1,Type=String,Description=\"Parent snarl\">\n\
         ##INFO=<ID=AT,Number=R,Type=String,Description=\"Allele traversal\">\n\
         ##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n\
         #CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n",
    );
    // Out-of-order child before popped parent, missing ID dot rescue, missing LV, and 300 normal rows.
    vcf.push_str(&make_record("chr1", 100, "child_ooo", "A", "G", "LV=1;PS=big_ooo"));
    vcf.push_str(&make_record("chr1", 100, "big_ooo", &"A".repeat(150), "C", "LV=0;AT=>1>2,>1>3"));
    vcf.push_str(&make_record("chr1", 120, ".", &"A".repeat(150), "C", "LV=0"));
    vcf.push_str(&make_record("chr1", 125, "dot_child", "A", "G", "LV=1;PS=."));
    vcf.push_str(&make_record("chr1", 130, "miss_lv", "A", "G", "LV=."));
    for i in 0..300u64 {
        let pos = 200 + i * 10;
        if i % 30 == 0 {
            vcf.push_str(&make_record("chr1", pos, &format!("pop_{i}"), &"G".repeat(120), "T", "LV=0"));
        } else if i % 30 == 1 {
            vcf.push_str(&make_record("chr1", pos, &format!("kid_{i}"), "A", "C", &format!("LV=1;PS=pop_{}", i - 1)));
        } else {
            vcf.push_str(&make_record("chr1", pos, &format!("top_{i}"), "A", "C", "LV=0"));
        }
    }

    let vcf_path = temp_path("rt.vcf");
    let vcf_gz_path = temp_path("rt.vcf.gz");
    let bcf_ob_path = temp_path("rt_ob.bcf");
    let bcf_ou_path = temp_path("rt_ou.bcf");
    let out_vcf_gz = temp_path("out.vcf.gz");
    let out_bcf_ob = temp_path("out_ob.bcf");
    let out_bcf_ou = temp_path("out_ou.bcf");
    let out_bcf_st = temp_path("out_st.bcf");
    fs::write(&vcf_path, &vcf).unwrap();

    // Generate fixtures with bcftools.
    assert!(Command::new("bcftools").args(["view", "-Oz", "--no-version", "-o", vcf_gz_path.to_str().unwrap(), vcf_path.to_str().unwrap()]).status().unwrap().success());
    assert!(Command::new("bcftools").args(["view", "-Ob", "--no-version", "-o", bcf_ob_path.to_str().unwrap(), vcf_path.to_str().unwrap()]).status().unwrap().success());
    assert!(Command::new("bcftools").args(["view", "-Ou", "--no-version", "-o", bcf_ou_path.to_str().unwrap(), vcf_path.to_str().unwrap()]).status().unwrap().success());

    // VCF reference run (two-pass + -d + -Oz -t 4)
    let vcf_res = Command::new(bin)
        .args(["-l", "0", "-r", "50", "-d", "-t", "4", "-Oz", "-i", vcf_gz_path.to_str().unwrap(), "-o", out_vcf_gz.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(vcf_res.status.success(), "{}", String::from_utf8_lossy(&vcf_res.stderr));
    let expected_body = bcftools_to_vcf_body(&fs::read(&out_vcf_gz).unwrap());
    let expected_debug = String::from_utf8(vcf_res.stderr).unwrap();

    // BCF -Ob two-pass (-t 4)
    let bcf_res = Command::new(bin)
        .args(["-l", "0", "-r", "50", "-d", "-t", "4", "-Ob", "-i", bcf_ob_path.to_str().unwrap(), "-o", out_bcf_ob.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(bcf_res.status.success(), "{}", String::from_utf8_lossy(&bcf_res.stderr));
    assert_eq!(bcftools_to_vcf_body(&fs::read(&out_bcf_ob).unwrap()), expected_body);
    assert_eq!(String::from_utf8(bcf_res.stderr).unwrap(), expected_debug);

    // BCF -Ou input -> -Ou output (-t 1 sync BgzfWriter path)
    let ubcf_res = Command::new(bin)
        .args(["-l", "0", "-r", "50", "-d", "-t", "1", "-Ou", "-i", bcf_ou_path.to_str().unwrap(), "-o", out_bcf_ou.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(ubcf_res.status.success(), "{}", String::from_utf8_lossy(&ubcf_res.stderr));
    assert_eq!(bcftools_to_vcf_body(&fs::read(&out_bcf_ou).unwrap()), expected_body);
    assert_eq!(String::from_utf8(ubcf_res.stderr).unwrap(), expected_debug);

    // BCF --streaming from -Ob emits late-pop warning matching VCF
    let bcf_st_res = Command::new(bin)
        .args(["-l", "0", "-r", "50", "--streaming", "-t", "4", "-Ob6", "-i", bcf_ob_path.to_str().unwrap(), "-o", out_bcf_st.to_str().unwrap()])
        .output()
        .unwrap();
    assert!(bcf_st_res.status.success());
    assert!(String::from_utf8(bcf_st_res.stderr).unwrap().contains("1 popped snarl IDs came after"));
    assert!(!bcftools_to_vcf_body(&fs::read(&out_bcf_st).unwrap()).contains("child_ooo"));

    // Verify BgzfWriter stored-block fallback on incompressible pseudo-random payload > 65280 B.
    let mut state = 0x1234_5678_9abc_def0u64;
    let payload: Vec<u8> = (0..140_000)
        .map(|_| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state & 0xff) as u8
        })
        .collect();
    for threads in [1usize, 4usize] {
        let p = temp_path(&format!("rand_t{threads}.bgzf"));
        {
            let mut w = BgzfWriter::new(fs::File::create(&p).unwrap(), Level::new(9), threads);
            w.write_all(&payload).unwrap();
            w.finish().unwrap();
        }
        let mut reader = InputReader::from_path(&p, threads).unwrap();
        let mut decoded = Vec::new();
        reader
            .for_each_chunk(|c| {
                decoded.extend_from_slice(c);
                Ok(())
            })
            .unwrap();
        assert_eq!(decoded, payload);
        let _ = fs::remove_file(&p);
    }

    for p in [vcf_path, vcf_gz_path, bcf_ob_path, bcf_ou_path, out_vcf_gz, out_bcf_ob, out_bcf_ou, out_bcf_st] {
        let _ = fs::remove_file(&p);
    }
}
