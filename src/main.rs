use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::PathBuf;
use std::process;

use clap::Parser;

use vcfbub::filter::{FilterConfig, run_streaming, run_two_pass};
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

    /// Write filtered VCF output to FILE instead of stdout.
    #[arg(short = 'o', long = "output", value_name = "FILE")]
    output: Option<PathBuf>,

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

    /// Keep an oversized site if it has no nested children in the VCF (requires two-pass file input).
    #[arg(long = "keep-childless")]
    keep_childless: bool,

    /// Single-pass streaming mode (assumes parent snarls precede their children, as emitted by vg deconstruct).
    #[arg(long = "streaming")]
    streaming: bool,

    /// Number of worker threads for parallel BGZF decompression.
    #[arg(short = 't', long = "threads", default_value_t = 1, value_name = "N")]
    threads: usize,

    /// Print debugging information about which sites are popped.
    #[arg(short = 'd', long = "debug")]
    debug: bool,
}

fn run() -> io::Result<()> {
    let cli = Cli::parse();
    let threads = cli.threads.max(1);

    let input_path = cli.input.or(cli.input_pos);
    let is_stdin = input_path.as_deref().is_none_or(|p| p.as_os_str() == "-");

    if cli.keep_childless && (cli.streaming || is_stdin) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "--keep-childless requires a file input and cannot be combined with --streaming or stdin",
        ));
    }

    let cmd_str = std::env::args()
        .collect::<Vec<_>>()
        .join(" ")
        .replace(['\r', '\n'], " ");

    let config = FilterConfig {
        max_level: cli.max_level.unwrap_or(i32::MAX),
        max_ref_length: cli.max_ref_length.unwrap_or(usize::MAX),
        max_allele_length: cli.max_allele_length.unwrap_or(usize::MAX),
        max_alt_length: cli.max_alt_length.unwrap_or(usize::MAX),
        max_indel_length: cli.max_indel_length.unwrap_or(usize::MAX),
        keep_childless: cli.keep_childless,
        threads,
        debug: cli.debug,
        command_header: Some(cmd_str),
    };

    let stdout_handle;
    let mut writer: BufWriter<Box<dyn Write>> = match cli.output {
        Some(ref out_path) => {
            let file = File::create(out_path)?;
            BufWriter::with_capacity(OUT_BUF_LEN, Box::new(file))
        }
        None => {
            stdout_handle = io::stdout();
            BufWriter::with_capacity(OUT_BUF_LEN, Box::new(stdout_handle.lock()))
        }
    };

    if is_stdin {
        let mut reader = InputReader::from_stdin(threads)?;
        run_streaming(&mut reader, &mut writer, &config)
    } else if cli.streaming {
        let path = input_path.as_deref().unwrap();
        let mut reader = InputReader::from_path(path, threads)?;
        run_streaming(&mut reader, &mut writer, &config)
    } else {
        let path = input_path.as_deref().unwrap();
        run_two_pass(path, &mut writer, &config)
    }
}

fn main() {
    if let Err(err) = run() {
        if err.kind() == io::ErrorKind::BrokenPipe {
            process::exit(0);
        }
        eprintln!("[vcfbub] error: {err}");
        process::exit(1);
    }
}
