use std::fs;
use std::io::Write;
use std::path::PathBuf;
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicUsize, Ordering};

use sirocco::Format;
use sirocco::deflate::Level;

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
