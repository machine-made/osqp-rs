// SPDX-License-Identifier: Apache-2.0
//! The first Rust block of README.md is `examples/quickstart.rs` without its licence line.
//! This keeps the README example from drifting away from the example that runs.

use std::fs;
use std::path::Path;

type TestError = Box<dyn std::error::Error>;

/// Return the lines of the first block fenced as rust, each ended by a newline.
fn first_rust_block(readme: &str) -> Option<String> {
    let mut lines = readme.lines();
    lines.by_ref().find(|line| line.trim_end() == "```rust")?;
    let mut block = String::new();
    for line in lines {
        if line.trim_end() == "```" {
            return Some(block);
        }
        block.push_str(line);
        block.push('\n');
    }
    None
}

#[test]
fn readme_example_is_the_quickstart_example() -> Result<(), TestError> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"));
    let readme = fs::read_to_string(root.join("README.md"))?;
    let example = fs::read_to_string(root.join("examples/quickstart.rs"))?;
    let block = first_rust_block(&readme).ok_or("README.md has no closed rust code block")?;
    let (header, body) = example
        .split_once('\n')
        .ok_or("examples/quickstart.rs has one line")?;
    assert!(
        header.starts_with("// SPDX-License-Identifier:"),
        "the first line of the example must be its licence line"
    );
    assert_eq!(
        block, body,
        "the README block differs from examples/quickstart.rs"
    );
    Ok(())
}
