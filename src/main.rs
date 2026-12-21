use std::fs::{self, File, Metadata};
use std::io::{self, BufWriter, IsTerminal, Write};
use std::path::{Path, PathBuf};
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
    about = "\nFilter vg deconstruct output using variant nesting information.\n\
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

    /// Filter sites whose max allele length is greater than LENGTH.
    #[arg(short = 'a', long = "max-allele-length", value_name = "LENGTH")]
    max_allele_length: Option<usize>,

    /// Filter sites whose reference allele is longer than LENGTH.
    #[arg(short = 'r', long = "max-ref-length", value_name = "LENGTH")]
    max_ref_length: Option<usize>,

    /// Single-pass streaming mode (assumes parent snarls precede their children, as emitted by vg deconstruct).
    #[arg(long = "streaming")]
    streaming: bool,

    /// Number of worker threads for parallel BGZF decompression.
    #[arg(short = 't', long = "threads", default_value_t = 1, value_name = "N")]
    threads: usize,

    /// Print debugging information about which sites are removed.
    #[arg(short = 'd', long = "debug")]
    debug: bool,
}

/// Whether two paths name the same file, hard links included.
#[cfg(unix)]
fn same_file(_: &Path, a: &Metadata, _: &Path, b: &Metadata) -> io::Result<bool> {
    use std::os::unix::fs::MetadataExt;
    Ok(a.dev() == b.dev() && a.ino() == b.ino())
}

#[cfg(not(unix))]
fn same_file(a: &Path, _: &Metadata, b: &Path, _: &Metadata) -> io::Result<bool> {
    Ok(fs::canonicalize(a)? == fs::canonicalize(b)?)
}

fn run() -> io::Result<()> {
    let cli = Cli::parse();
    let threads = cli.threads.max(1);

    let input_path = cli.input.or(cli.input_pos);
    let is_stdin = input_path.as_deref().is_none_or(|p| p.as_os_str() == "-");

    let config = FilterConfig {
        max_level: cli.max_level.unwrap_or(i32::MAX),
        max_ref_length: cli.max_ref_length.unwrap_or(usize::MAX),
        max_allele_length: cli.max_allele_length.unwrap_or(usize::MAX),
        threads,
        debug: cli.debug,
    };

    if is_stdin && io::stdin().is_terminal() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "no input VCF given (use -i FILE, a positional FILE, or pipe it to stdin)",
        ));
    }
    // Check the input before -o creates (and truncates) the output file.
    if let Some(inp) = input_path.as_deref().filter(|_| !is_stdin) {
        let in_meta = fs::metadata(inp).map_err(|e| {
            io::Error::new(e.kind(), format!("cannot open input {}: {e}", inp.display()))
        })?;
        if let Some(out) = cli.output.as_deref() {
            match fs::metadata(out) {
                Ok(out_meta) if same_file(inp, &in_meta, out, &out_meta)? => {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        "output file is the input file",
                    ));
                }
                Ok(_) => {}
                Err(e) if e.kind() == io::ErrorKind::NotFound => {}
                Err(e) => return Err(e),
            }
        }
    }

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
