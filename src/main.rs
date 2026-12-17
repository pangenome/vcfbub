use std::io::{self, BufWriter};
use std::path::PathBuf;
use std::process;

use clap::Parser;

use vcfbub::filter::{FilterConfig, run_two_pass};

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
    /// Filter this input VCF file.
    #[arg(short = 'i', long = "input", value_name = "FILE", required = true)]
    input: PathBuf,

    /// Filter sites with LV > LEVEL.
    #[arg(short = 'l', long = "max-level", value_name = "LEVEL")]
    max_level: Option<i32>,

    /// Filter sites whose max allele length is greater than LENGTH.
    #[arg(short = 'a', long = "max-allele-length", value_name = "LENGTH")]
    max_allele_length: Option<usize>,

    /// Filter sites whose reference allele is longer than LENGTH.
    #[arg(short = 'r', long = "max-ref-length", value_name = "LENGTH")]
    max_ref_length: Option<usize>,

    /// Print debugging information about which sites are removed.
    #[arg(short = 'd', long = "debug")]
    debug: bool,
}

fn run() -> io::Result<()> {
    let cli = Cli::parse();
    let config = FilterConfig {
        max_level: cli.max_level.unwrap_or(i32::MAX),
        max_ref_length: cli.max_ref_length.unwrap_or(usize::MAX),
        max_allele_length: cli.max_allele_length.unwrap_or(usize::MAX),
        debug: cli.debug,
    };
    let stdout = io::stdout();
    let mut writer = BufWriter::with_capacity(OUT_BUF_LEN, stdout.lock());
    run_two_pass(&cli.input, &mut writer, &config)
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
