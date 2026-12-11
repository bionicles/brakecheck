default:
    @just --list

# Install the command in Cargo's bin directory.
install:
    cargo install --locked --path crates/brakecheck-cli

# Run the Rust suite and offline citation tests.
test:
    cargo test --release --locked
    python3 -B -m unittest discover -s scripts

# Run from source without changing the shipped Relate store.
demo:
    cargo build --locked --release --bin brakecheck-cli
    mkdir -p target
    cargo run --locked --release --quiet --bin brakecheck-cli -- check --drug Dupixent --readout STAT6 --through JAK1 --through GATA3 --through ABAT --no-write
    cargo run --locked --release --quiet --bin brakecheck-cli -- check --drug Dupixent --readout STAT6 --through JAK1 --through GATA3 --through ABAT --no-write --json > target/demo.json
    @echo "Open docs/viewer.html in a browser and select target/demo.json."
