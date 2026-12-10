mod cli;

fn main() -> std::process::ExitCode {
    use clap::Parser;
    let args = cli::Args::parse();
    match args.run() {
        Ok(()) => std::process::ExitCode::SUCCESS,
        Err(error) => {
            eprintln!("kira-umi: {error}");
            std::process::ExitCode::FAILURE
        }
    }
}
