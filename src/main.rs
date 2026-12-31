use std::fs::{self, File, Metadata};
use std::io::{self, BufWriter, IsTerminal, Write};
use std::path::{Path, PathBuf};
use std::process;

use clap::Parser;
use sirocco::deflate::Level;

use vcfbub::bgzf_writer::BgzfWriter;
use vcfbub::filter::{FilterConfig, run_streaming, run_two_pass};
use vcfbub::gzip::{InputFormat, InputReader};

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
    /// Filter this input VCF/BCF file (.vcf, .vcf.gz, .bcf, or '-' for stdin).
    #[arg(short = 'i', long = "input", value_name = "FILE", conflicts_with = "input_pos")]
    input: Option<PathBuf>,

    /// Input VCF/BCF file (.vcf, .vcf.gz, .bcf, or '-' for stdin). Reads stdin if omitted.
    #[arg(value_name = "FILE")]
    input_pos: Option<PathBuf>,

    /// Write filtered VCF/BCF output to FILE instead of stdout.
    #[arg(short = 'o', long = "output", value_name = "FILE")]
    output: Option<PathBuf>,

    /// Output format (bcftools-compatible): v (VCF), z[0-9] (BGZF VCF), b[0-9] (BGZF BCF2), u (uncompressed BGZF BCF2).
    #[arg(short = 'O', long = "output-type", value_name = "TYPE")]
    output_type: Option<String>,

    /// BGZF compression level (0..=9) when using -Oz/-Ob or .gz/.bcf output without an explicit level digit.
    #[arg(long = "compress-level", default_value_t = 4, value_name = "0..9")]
    compress_level: u8,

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

    /// Number of worker threads for parallel BGZF decompression and compression.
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

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum OutputType {
    VcfPlain,
    VcfBgzf(u8),
    BcfBgzf(u8),
}

fn parse_output_type(spec: &str, default_level: u8) -> io::Result<OutputType> {
    let bytes = spec.as_bytes();
    let parse_level = |rest: &[u8]| -> io::Result<u8> {
        if rest.is_empty() {
            return Ok(default_level);
        }
        if rest.len() == 1 && rest[0].is_ascii_digit() {
            return Ok(rest[0] - b'0');
        }
        Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("invalid --output-type '{spec}': expected v, z[0-9], b[0-9], or u"),
        ))
    };
    match bytes.first() {
        Some(b'v') if bytes.len() == 1 => Ok(OutputType::VcfPlain),
        Some(b'z') => Ok(OutputType::VcfBgzf(parse_level(&bytes[1..])?)),
        Some(b'b') => Ok(OutputType::BcfBgzf(parse_level(&bytes[1..])?)),
        Some(b'u') if bytes.len() == 1 => Ok(OutputType::BcfBgzf(0)),
        _ => Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("invalid --output-type '{spec}': expected v, z[0-9], b[0-9], or u"),
        )),
    }
}

fn resolve_output_type(
    explicit: Option<&str>,
    out_path: Option<&Path>,
    in_fmt: InputFormat,
    default_level: u8,
) -> io::Result<OutputType> {
    let out_type = if let Some(spec) = explicit {
        parse_output_type(spec, default_level)?
    } else if let Some(ext) = out_path.and_then(|p| p.extension()).and_then(|e| e.to_str()) {
        match ext {
            "bcf" => OutputType::BcfBgzf(default_level),
            "gz" => OutputType::VcfBgzf(default_level),
            "vcf" => OutputType::VcfPlain,
            _ => match in_fmt {
                InputFormat::Vcf => OutputType::VcfPlain,
                InputFormat::Bcf => OutputType::BcfBgzf(default_level),
            },
        }
    } else {
        match in_fmt {
            InputFormat::Vcf => OutputType::VcfPlain,
            InputFormat::Bcf => OutputType::BcfBgzf(default_level),
        }
    };

    match (in_fmt, out_type) {
        (InputFormat::Vcf, OutputType::BcfBgzf(_)) => Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "cannot write BCF output from VCF input; convert input to BCF or use -Ov/-Oz",
        )),
        (InputFormat::Bcf, OutputType::VcfPlain | OutputType::VcfBgzf(_)) => Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "cannot write VCF output from BCF input; convert input to VCF or use -Ob/-Ou",
        )),
        _ => Ok(out_type),
    }
}

fn run_with_writer<W: Write>(
    writer: &mut W,
    streaming_reader: Option<&mut InputReader<'_>>,
    two_pass_path: Option<&Path>,
    config: &FilterConfig,
) -> io::Result<()> {
    if let Some(reader) = streaming_reader {
        run_streaming(reader, writer, config)
    } else {
        run_two_pass(two_pass_path.unwrap(), writer, config)
    }
}

fn run() -> io::Result<()> {
    let cli = Cli::parse();
    let threads = cli.threads.max(1);
    if cli.compress_level > 9 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "--compress-level must be between 0 and 9",
        ));
    }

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
            "no input VCF/BCF given (use -i FILE, a positional FILE, or pipe it to stdin)",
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

    let mut streaming_reader = if is_stdin {
        Some(InputReader::from_stdin(threads)?)
    } else if cli.streaming {
        Some(InputReader::from_path(input_path.as_deref().unwrap(), threads)?)
    } else {
        None
    };

    let in_fmt = match streaming_reader.as_mut() {
        Some(reader) => reader.peek_format()?,
        None => InputReader::from_path(input_path.as_deref().unwrap(), 1)?.peek_format()?,
    };
    let out_type = resolve_output_type(
        cli.output_type.as_deref(),
        cli.output.as_deref(),
        in_fmt,
        cli.compress_level,
    )?;

    let raw_out: Box<dyn Write + Send> = match cli.output {
        Some(ref out_path) => Box::new(File::create(out_path)?),
        None => Box::new(io::stdout()),
    };
    let mut buf_out = BufWriter::with_capacity(OUT_BUF_LEN, raw_out);

    match out_type {
        OutputType::VcfPlain => run_with_writer(
            &mut buf_out,
            streaming_reader.as_mut(),
            input_path.as_deref(),
            &config,
        ),
        OutputType::VcfBgzf(level) | OutputType::BcfBgzf(level) => {
            let mut bgzf = BgzfWriter::new(buf_out, Level::new(level), threads);
            run_with_writer(
                &mut bgzf,
                streaming_reader.as_mut(),
                input_path.as_deref(),
                &config,
            )?;
            bgzf.finish()
        }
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
