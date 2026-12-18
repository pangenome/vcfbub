use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process;

use clap::Parser;
use sirocco::deflate::Level;

use vcfbub::bgzf_writer::BgzfWriter;
use vcfbub::filter::{FilterConfig, RunStats, run_streaming, run_two_pass};
use vcfbub::gzip::InputReader;

const OUT_BUF_LEN: usize = 256 * 1024;

#[derive(Parser, Debug)]
#[command(
    name = "vcfbub",
    version,
    author = "Erik Garrison <erik.garrison@gmail.com>",
    about = "Filter vg deconstruct output using variant nesting information.",
    long_about = "Filter vg deconstruct output using variant nesting information.\n\
                  This uses the snarl tree decomposition to describe the nesting of variant bubbles.\n\
                  Nesting information must be given in LV (level) and PS (parent snarl) tags."
)]
struct Cli {
    /// Filter this input VCF file (.vcf, .vcf.gz, or '-' for stdin).
    #[arg(short = 'i', long = "input", value_name = "FILE", conflicts_with = "input_pos")]
    input: Option<PathBuf>,
    /// Input VCF file (.vcf, .vcf.gz, or '-' for stdin). Reads stdin if omitted.
    #[arg(value_name = "FILE")]
    input_pos: Option<PathBuf>,
    /// Write filtered VCF output to FILE instead of stdout (auto-BGZF if ending with .gz).
    #[arg(short = 'o', long = "output", value_name = "FILE")]
    output: Option<PathBuf>,
    /// Compress output as parallel BGZF (even to stdout).
    #[arg(short = 'z', long = "bgzip")]
    bgzip: bool,
    /// BGZF compression level (0..=9) when using --bgzip or .gz output.
    #[arg(long = "compress-level", default_value_t = 4, value_name = "0..9")]
    compress_level: u8,
    /// Filter sites with LV > LEVEL.
    #[arg(short = 'l', long = "max-level", value_name = "LEVEL")]
    max_level: Option<i32>,
    /// Pop sites whose reference allele length (or SV END span) is > LENGTH.
    #[arg(short = 'r', long = "max-ref-length", value_name = "LENGTH")]
    max_ref_length: Option<usize>,
    /// Pop sites whose max allele length (REF or ALT) is > LENGTH.
    #[arg(short = 'a', long = "max-allele-length", value_name = "LENGTH")]
    max_allele_length: Option<usize>,
    /// Pop sites whose max alternate allele length (excluding REF) is > LENGTH.
    #[arg(long = "max-alt-length", value_name = "LENGTH")]
    max_alt_length: Option<usize>,
    /// Pop sites whose max |len(ALT) - len(REF)| (or |SVLEN|) is > LENGTH.
    #[arg(long = "max-indel-length", value_name = "LENGTH")]
    max_indel_length: Option<usize>,
    /// Pop sites with more than COUNT alternate alleles.
    #[arg(long = "max-alleles", value_name = "COUNT")]
    max_alleles: Option<usize>,
    /// Pop sites whose total summed alternate allele sequence length is > LENGTH.
    #[arg(long = "max-total-alt-length", value_name = "LENGTH")]
    max_total_alt_length: Option<usize>,
    /// Strip INFO/AT tags and header definition from emitted records.
    #[arg(long = "drop-at")]
    drop_at: bool,
    /// Comma-separated INFO tag keys to strip from emitted records and headers.
    #[arg(long = "strip-info", value_name = "TAGS")]
    strip_info: Option<String>,
    /// Drop sites where all alternate alleles have INFO/AC == 0.
    #[arg(long = "filter-ac0")]
    filter_ac0: bool,
    /// Drop AC==0 sites, trim unused ALT alleles (subsetting Number=A/R INFO tags & remapping GTs), and evaluate length limits on called alleles.
    #[arg(long = "trim-unused-alleles")]
    trim_unused_alleles: bool,
    /// Keep an oversized site if it has no surviving nested children in the VCF (requires two-pass file input).
    #[arg(long = "keep-childless")]
    keep_childless: bool,
    /// Write popped bubble regions and promoted child counts as BED to FILE.
    #[arg(long = "popped-bed", value_name = "FILE")]
    popped_bed: Option<PathBuf>,
    /// Print run summary as JSON + text to stderr.
    #[arg(long = "stats")]
    stats: bool,
    /// Single-pass streaming mode (assumes parent snarls precede their children, as emitted by vg deconstruct).
    #[arg(long = "streaming")]
    streaming: bool,
    /// Number of worker threads for parallel BGZF decompression and compression.
    #[arg(short = 't', long = "threads", default_value_t = 1, value_name = "N")]
    threads: usize,
    /// Print debugging information about which sites are popped.
    #[arg(short = 'd', long = "debug")]
    debug: bool,
}

fn run_filter<W: Write>(
    input: Option<&Path>,
    is_stdin: bool,
    streaming: bool,
    threads: usize,
    writer: &mut W,
    cfg: &FilterConfig,
) -> io::Result<RunStats> {
    if is_stdin {
        run_streaming(&mut InputReader::from_stdin(threads)?, writer, cfg)
    } else if streaming {
        run_streaming(&mut InputReader::from_path(input.unwrap(), threads)?, writer, cfg)
    } else {
        run_two_pass(input.unwrap(), writer, cfg)
    }
}

fn run() -> io::Result<()> {
    let cli = Cli::parse();
    let threads = cli.threads.max(1);
    if cli.compress_level > 9 {
        return Err(io::Error::new(io::ErrorKind::InvalidInput, "--compress-level must be between 0 and 9"));
    }

    let input_path = cli.input.or(cli.input_pos);
    let is_stdin = input_path.as_deref().is_none_or(|p| p.as_os_str() == "-");
    if cli.keep_childless && (cli.streaming || is_stdin) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "--keep-childless requires a file input and cannot be combined with --streaming or stdin",
        ));
    }

    let mut strip_info: Vec<Box<[u8]>> = cli.drop_at.then(|| Box::from(&b"AT"[..])).into_iter().collect();
    for b in cli.strip_info.iter().flat_map(|s| s.split(',')).map(|t| t.trim().as_bytes()).filter(|b| !b.is_empty()) {
        if !strip_info.iter().any(|existing| existing.as_ref() == b) {
            strip_info.push(Box::from(b));
        }
    }

    let cmd_str = std::env::args().collect::<Vec<_>>().join(" ").replace(['\r', '\n'], " ");
    let config = FilterConfig {
        max_level: cli.max_level.unwrap_or(i32::MAX),
        max_ref_length: cli.max_ref_length.unwrap_or(usize::MAX),
        max_allele_length: cli.max_allele_length.unwrap_or(usize::MAX),
        max_alt_length: cli.max_alt_length.unwrap_or(usize::MAX),
        max_indel_length: cli.max_indel_length.unwrap_or(usize::MAX),
        max_alleles: cli.max_alleles.unwrap_or(usize::MAX),
        max_total_alt_length: cli.max_total_alt_length.unwrap_or(usize::MAX),
        keep_childless: cli.keep_childless,
        filter_ac0: cli.filter_ac0 || cli.trim_unused_alleles,
        trim_unused_alleles: cli.trim_unused_alleles,
        strip_info,
        popped_bed: cli.popped_bed.clone(),
        threads,
        debug: cli.debug,
        command_header: Some(cmd_str),
    };

    let auto_gz = cli.output.as_deref().and_then(|p| p.extension()).is_some_and(|e| e == "gz");
    let raw_out: Box<dyn Write + Send> = match cli.output {
        Some(ref p) => Box::new(File::create(p)?),
        None => Box::new(io::stdout()),
    };
    let buf_out = BufWriter::with_capacity(OUT_BUF_LEN, raw_out);
    let stats = if cli.bgzip || auto_gz {
        let mut bgzf = BgzfWriter::new(buf_out, Level::new(cli.compress_level), threads);
        let st = run_filter(input_path.as_deref(), is_stdin, cli.streaming, threads, &mut bgzf, &config)?;
        bgzf.finish()?;
        st
    } else {
        let mut plain = buf_out;
        run_filter(input_path.as_deref(), is_stdin, cli.streaming, threads, &mut plain, &config)?
    };

    if cli.stats { stats.print_stderr(); }
    Ok(())
}

fn main() {
    if let Err(err) = run() {
        if err.kind() == io::ErrorKind::BrokenPipe { process::exit(0); }
        eprintln!("[vcfbub] error: {err}");
        process::exit(1);
    }
}
