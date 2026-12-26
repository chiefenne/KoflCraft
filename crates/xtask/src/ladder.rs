//! The regression ladder (`cargo xtask ladder`): the flagship meshes that
//! must always pass, each within a time and a memory budget.
//!
//! The cases are in `tests/ladder/ladder.toml`. Each runs its shell steps
//! with bash in its own folder under the work directory, with `kofl` (the
//! release binary) on the PATH and `$ROOT` the repository, under a hard
//! limit of twice its time budget (`timeout -s KILL`) and of its address
//! space (`ulimit -v`). The peak resident memory is the largest `VmHWM` of
//! the case's processes, read from `/proc` while it runs (Linux; elsewhere
//! it is not measured). A case passes when its steps finish, its time and
//! peak memory stay within the budget, and the mesh evidence it writes
//! has a cell count in the expected band and no inverted faces.
//!
//! The table of results goes to standard output, to `$GITHUB_STEP_SUMMARY`
//! when that is set, and as JSON to `<work>/ladder.json`.

use serde::Deserialize;
use std::collections::{BTreeMap, HashSet};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::time::{Duration, Instant};

#[derive(Deserialize)]
struct Ladder {
    case: Vec<Case>,
}

#[derive(Deserialize, Clone)]
struct Case {
    name: String,
    title: String,
    /// Sets the case belongs to: `pr` (every pull request), `full`.
    sets: Vec<String>,
    seconds: f64,
    memory_mib: f64,
    /// Folder (in the case folder) with `mesh-evidence.json`.
    output: String,
    /// Expected cell count, inclusive.
    cells: [u64; 2],
    /// Expected fluid volume and its relative tolerance (optional).
    volume: Option<f64>,
    volume_tolerance: Option<f64>,
    script: String,
}

/// The outcome of one case.
struct Outcome {
    case: Case,
    seconds: f64,
    memory_mib: Option<f64>,
    cells: Option<u64>,
    problems: Vec<String>,
}

pub struct Options {
    pub set: String,
    pub kofl: PathBuf,
    pub work: PathBuf,
    pub only: Vec<String>,
}

pub fn run(root: &Path, opts: &Options) -> Result<bool, String> {
    let text = std::fs::read_to_string(root.join("tests/ladder/ladder.toml"))
        .map_err(|e| format!("tests/ladder/ladder.toml: {e}"))?;
    let ladder: Ladder =
        toml::from_str(&text).map_err(|e| format!("tests/ladder/ladder.toml: {e}"))?;
    let mut names = HashSet::new();
    for c in &ladder.case {
        if !names.insert(c.name.as_str()) {
            return Err(format!("ladder: case {} twice", c.name));
        }
    }
    for o in &opts.only {
        if !names.contains(o.as_str()) {
            return Err(format!("ladder: no case {o}"));
        }
    }
    let kofl = opts
        .kofl
        .canonicalize()
        .map_err(|e| format!("{}: {e}", opts.kofl.display()))?;
    let bin = kofl
        .parent()
        .ok_or("ladder: the kofl path has no folder")?
        .to_path_buf();
    if !kofl.ends_with("kofl") {
        return Err("ladder: --kofl must name the kofl binary".into());
    }
    std::fs::create_dir_all(&opts.work).map_err(|e| format!("{}: {e}", opts.work.display()))?;
    let work = opts.work.canonicalize().map_err(|e| e.to_string())?;
    let root = root.canonicalize().map_err(|e| e.to_string())?;
    let chosen: Vec<Case> = ladder
        .case
        .into_iter()
        .filter(|c| {
            if opts.only.is_empty() {
                c.sets.contains(&opts.set)
            } else {
                opts.only.contains(&c.name)
            }
        })
        .collect();
    if chosen.is_empty() {
        return Err(format!("ladder: no case in set {}", opts.set));
    }
    let path = format!(
        "{}:{}",
        bin.display(),
        std::env::var("PATH").unwrap_or_default()
    );
    let mut outcomes = Vec::new();
    for case in chosen {
        eprintln!("ladder: {} ...", case.name);
        let o = run_case(&case, &root, &work, &path);
        eprintln!(
            "ladder: {} {} in {:.1} s{}",
            case.name,
            if o.problems.is_empty() {
                "passed"
            } else {
                "FAILED"
            },
            o.seconds,
            o.memory_mib
                .map(|m| format!(", peak {m:.0} MiB"))
                .unwrap_or_default()
        );
        for p in &o.problems {
            eprintln!("ladder:   {p}");
        }
        outcomes.push(o);
    }
    let label = if opts.only.is_empty() {
        opts.set.clone()
    } else {
        "chosen cases".to_string()
    };
    let table = table(&outcomes, &label);
    println!("{table}");
    if let Ok(summary) = std::env::var("GITHUB_STEP_SUMMARY") {
        let old = std::fs::read_to_string(&summary).unwrap_or_default();
        let _ = std::fs::write(&summary, old + &table + "\n");
    }
    let json: Vec<serde_json::Value> = outcomes
        .iter()
        .map(|o| {
            serde_json::json!({
                "case": o.case.name,
                "passed": o.problems.is_empty(),
                "seconds": o.seconds,
                "seconds_budget": o.case.seconds,
                "peak_memory_mib": o.memory_mib,
                "memory_budget_mib": o.case.memory_mib,
                "cells": o.cells,
                "cells_expected": o.case.cells,
                "problems": o.problems,
            })
        })
        .collect();
    let _ = std::fs::write(
        work.join("ladder.json"),
        serde_json::to_string_pretty(&json).unwrap_or_default(),
    );
    Ok(outcomes.iter().all(|o| o.problems.is_empty()))
}

fn run_case(case: &Case, root: &Path, work: &Path, path: &str) -> Outcome {
    let mut o = Outcome {
        case: case.clone(),
        seconds: 0.0,
        memory_mib: None,
        cells: None,
        problems: Vec::new(),
    };
    let dir = work.join(&case.name);
    if dir.exists()
        && let Err(e) = std::fs::remove_dir_all(&dir)
    {
        o.problems
            .push(format!("cannot clear {}: {e}", dir.display()));
        return o;
    }
    if let Err(e) = std::fs::create_dir_all(&dir) {
        o.problems
            .push(format!("cannot make {}: {e}", dir.display()));
        return o;
    }
    // hard limits: twice the budgets; the address space also covers the
    // thread stacks and allocator arenas a resident budget does not see
    let hard_seconds = (2.0 * case.seconds).ceil() as u64;
    let address_kib = ((2.0 * case.memory_mib + 2048.0) * 1024.0) as u64;
    let script = format!("ulimit -v {address_kib}\n{}", case.script);
    let logs = std::fs::File::create(dir.join("ladder-stdout.log"))
        .and_then(|out| Ok((out, std::fs::File::create(dir.join("ladder-stderr.log"))?)));
    let (out, err) = match logs {
        Ok(l) => l,
        Err(e) => {
            o.problems.push(format!("cannot write the logs: {e}"));
            return o;
        }
    };
    let start = Instant::now();
    let child = Command::new("timeout")
        .args(["-s", "KILL", &hard_seconds.to_string(), "bash", "-e", "-c"])
        .arg(&script)
        .current_dir(&dir)
        .env("PATH", path)
        .env("ROOT", root)
        .stdout(Stdio::from(out))
        .stderr(Stdio::from(err))
        .spawn();
    let mut child = match child {
        Ok(c) => c,
        Err(e) => {
            o.problems.push(format!("cannot start: {e}"));
            return o;
        }
    };
    let top = child.id();
    let mut peak: Option<f64> = None;
    let status = loop {
        match child.try_wait() {
            Ok(Some(s)) => break Some(s),
            Ok(None) => {}
            Err(e) => {
                o.problems.push(format!("wait: {e}"));
                break None;
            }
        }
        if let Some(m) = peak_of_tree(top) {
            peak = Some(peak.map_or(m, |p: f64| p.max(m)));
        }
        std::thread::sleep(Duration::from_millis(100));
    };
    o.seconds = start.elapsed().as_secs_f64();
    o.memory_mib = peak;
    match status {
        Some(s) if s.success() => {}
        Some(s) => {
            let tail = std::fs::read_to_string(dir.join("ladder-stderr.log")).unwrap_or_default();
            let tail: String = tail
                .lines()
                .rev()
                .take(3)
                .collect::<Vec<_>>()
                .into_iter()
                .rev()
                .collect::<Vec<_>>()
                .join(" | ");
            let why = match s.code() {
                Some(137) => format!("killed after {:.0} s (time or memory limit)", o.seconds),
                Some(c) => format!("a step failed (exit {c}): {tail}"),
                None => "killed by a signal".to_string(),
            };
            o.problems.push(why);
        }
        None => {}
    }
    if o.seconds > case.seconds {
        o.problems.push(format!(
            "{:.1} s is over the budget of {:.0} s",
            o.seconds, case.seconds
        ));
    }
    if let Some(m) = peak
        && m > case.memory_mib
    {
        o.problems.push(format!(
            "peak memory {m:.0} MiB is over the budget of {:.0} MiB",
            case.memory_mib
        ));
    }
    if !o.problems.is_empty() {
        return o;
    }
    let evidence = dir.join(&case.output).join("mesh-evidence.json");
    let summary = std::fs::read(&evidence)
        .map_err(|e| e.to_string())
        .and_then(|b| serde_json::from_slice::<serde_json::Value>(&b).map_err(|e| e.to_string()));
    let summary = match summary {
        Ok(v) => v["summary"].clone(),
        Err(e) => {
            o.problems.push(format!("{}: {e}", evidence.display()));
            return o;
        }
    };
    let cells = summary["cells"].as_u64();
    o.cells = cells;
    match cells {
        Some(n) if n >= case.cells[0] && n <= case.cells[1] => {}
        Some(n) => o.problems.push(format!(
            "{n} cells, expected {} to {}",
            case.cells[0], case.cells[1]
        )),
        None => o.problems.push("the evidence has no cell count".into()),
    }
    if summary["inverted_faces"].as_u64() != Some(0) {
        o.problems
            .push(format!("inverted faces: {}", summary["inverted_faces"]));
    }
    if let Some(want) = case.volume {
        let tol = case.volume_tolerance.unwrap_or(1e-9);
        match summary["total_volume"].as_f64() {
            Some(v) if ((v - want) / want).abs() <= tol => {}
            Some(v) => o
                .problems
                .push(format!("volume {v}, expected {want} within {tol} of it")),
            None => o.problems.push("the evidence has no volume".into()),
        }
    }
    o
}

/// Largest peak resident memory (MiB) among `top` and its descendants.
fn peak_of_tree(top: u32) -> Option<f64> {
    let entries = std::fs::read_dir("/proc").ok()?;
    let mut parent: BTreeMap<u32, u32> = BTreeMap::new();
    for e in entries.flatten() {
        let Ok(pid) = e.file_name().to_string_lossy().parse::<u32>() else {
            continue;
        };
        let Ok(stat) = std::fs::read_to_string(e.path().join("stat")) else {
            continue;
        };
        // the command name is in parentheses and may hold spaces
        let Some(rest) = stat.rfind(')').map(|i| &stat[i + 1..]) else {
            continue;
        };
        if let Some(ppid) = rest.split_whitespace().nth(1).and_then(|s| s.parse().ok()) {
            parent.insert(pid, ppid);
        }
    }
    let mut best: Option<f64> = None;
    for &pid in parent.keys() {
        let mut p = pid;
        let mut inside = p == top;
        for _ in 0..64 {
            if inside || p <= 1 {
                break;
            }
            p = parent.get(&p).copied().unwrap_or(0);
            inside = p == top;
        }
        if !inside {
            continue;
        }
        let Ok(status) = std::fs::read_to_string(format!("/proc/{pid}/status")) else {
            continue;
        };
        for line in status.lines() {
            if let Some(v) = line.strip_prefix("VmHWM:") {
                let kib: f64 = v
                    .trim()
                    .trim_end_matches("kB")
                    .trim()
                    .parse()
                    .unwrap_or(0.0);
                let mib = kib / 1024.0;
                best = Some(best.map_or(mib, |b| b.max(mib)));
            }
        }
    }
    best
}

fn table(outcomes: &[Outcome], set: &str) -> String {
    let mut s = String::new();
    let passed = outcomes.iter().filter(|o| o.problems.is_empty()).count();
    let _ = writeln!(
        s,
        "### Regression ladder ({set}): {passed} of {} passed\n",
        outcomes.len()
    );
    let _ = writeln!(
        s,
        "| Case | Result | Time (budget) | Peak memory (budget) | Cells (expected) |"
    );
    let _ = writeln!(s, "|---|---|---|---|---|");
    for o in outcomes {
        let result = if o.problems.is_empty() {
            "passed".to_string()
        } else {
            format!("**failed**: {}", o.problems.join("; "))
        };
        let memory = o
            .memory_mib
            .map_or("not measured".to_string(), |m| format!("{m:.0} MiB"));
        let cells = o.cells.map_or("-".to_string(), |c| c.to_string());
        let _ = writeln!(
            s,
            "| {} | {} | {:.1} s ({:.0} s) | {} ({:.0} MiB) | {} ({} to {}) |",
            o.case.title,
            result,
            o.seconds,
            o.case.seconds,
            memory,
            o.case.memory_mib,
            cells,
            o.case.cells[0],
            o.case.cells[1]
        );
    }
    s
}
