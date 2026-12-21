//! Your own TPMS formula (PS-09): an expression in the phase angles
//! `X`, `Y`, `Z` (X = 2π x / Lx, ...), parsed once and evaluated with
//! dual numbers, so its gradient is exact.
//!
//! Grammar: numbers, `X Y Z`, `pi`, `+ - * / ^` (power binds tightest and
//! to the right, a leading minus applies after it: `-X^2` is `-(X^2)`),
//! parentheses, and the functions `sin cos tan exp log sqrt abs` and
//! `min max` with two arguments.

use crate::dual::Dual;

/// The longest formula accepted, in bytes.
pub const MAX_LEN: usize = 4096;
/// The deepest nesting accepted (parentheses, powers, calls).
const MAX_DEPTH: usize = 64;

#[derive(Clone, Debug, PartialEq)]
enum Node {
    Num(f64),
    Var(usize),
    Neg(Box<Node>),
    Bin(Op, Box<Node>, Box<Node>),
    Call(Fun, Vec<Node>),
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Op {
    Add,
    Sub,
    Mul,
    Div,
    Pow,
}

#[derive(Clone, Copy, Debug, PartialEq)]
enum Fun {
    Sin,
    Cos,
    Tan,
    Exp,
    Log,
    Sqrt,
    Abs,
    Min,
    Max,
}

impl Fun {
    fn of(name: &str) -> Option<(Self, usize)> {
        Some(match name {
            "sin" => (Self::Sin, 1),
            "cos" => (Self::Cos, 1),
            "tan" => (Self::Tan, 1),
            "exp" => (Self::Exp, 1),
            "log" => (Self::Log, 1),
            "sqrt" => (Self::Sqrt, 1),
            "abs" => (Self::Abs, 1),
            "min" => (Self::Min, 2),
            "max" => (Self::Max, 2),
            _ => return None,
        })
    }
}

/// A parsed formula.
#[derive(Clone, Debug, PartialEq)]
pub struct Formula {
    text: String,
    root: Node,
}

/// Why a formula was refused, with the byte position in the text.
#[derive(Clone, Debug, PartialEq)]
pub struct FormulaError {
    pub position: usize,
    pub message: String,
}

impl std::fmt::Display for FormulaError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "{} (at character {})", self.message, self.position + 1)
    }
}

struct Parser<'a> {
    s: &'a [u8],
    i: usize,
    depth: usize,
}

impl Formula {
    pub fn parse(text: &str) -> Result<Self, FormulaError> {
        if text.len() > MAX_LEN {
            return Err(FormulaError {
                position: MAX_LEN,
                message: format!("the formula is longer than {MAX_LEN} characters"),
            });
        }
        let mut p = Parser {
            s: text.as_bytes(),
            i: 0,
            depth: 0,
        };
        let root = p.expr()?;
        p.skip();
        if p.i < p.s.len() {
            return Err(p.error("unexpected text after the end of the formula"));
        }
        Ok(Self {
            text: text.to_string(),
            root,
        })
    }

    pub fn text(&self) -> &str {
        &self.text
    }

    /// The value and gradient at the phase angles `x`.
    pub fn eval(&self, x: [Dual; 3]) -> Dual {
        eval(&self.root, &x)
    }

    /// The formula as a WGSL expression in the `f32` variables `X`, `Y`
    /// and `Z`, for MurmelCraft's preview (PS-39). Every operation is
    /// bracketed, so WGSL's precedence never matters. A power with a whole
    /// constant exponent up to 16 becomes a product (WGSL's `pow` is
    /// undefined for a negative base, Rust's `powf` is not); any other
    /// power is `pow`.
    pub fn to_wgsl(&self) -> String {
        wgsl(&self.root)
    }
}

/// A number as a WGSL float literal.
fn wgsl_number(v: f64) -> String {
    let t = format!("{v:?}");
    if t.contains(['.', 'e', 'E']) || t.contains("inf") || t.contains("NaN") {
        t
    } else {
        format!("{t}.0")
    }
}

fn wgsl(n: &Node) -> String {
    match n {
        Node::Num(v) => wgsl_number(*v),
        Node::Var(i) => ["X", "Y", "Z"][(*i).min(2)].to_string(),
        Node::Neg(a) => format!("(-{})", wgsl(a)),
        Node::Bin(Op::Pow, a, b) => {
            let base = wgsl(a);
            let constant = match &**b {
                Node::Num(e) => Some(*e),
                Node::Neg(n) => match **n {
                    Node::Num(e) => Some(-e),
                    _ => None,
                },
                _ => None,
            };
            match constant {
                Some(e) if e.fract() == 0.0 && e.abs() <= 16.0 => {
                    let k = e.abs() as usize;
                    let product = if k == 0 {
                        "1.0".to_string()
                    } else {
                        vec![base.as_str(); k].join(" * ")
                    };
                    if e < 0.0 {
                        format!("(1.0 / ({product}))")
                    } else {
                        format!("({product})")
                    }
                }
                _ => format!("pow({base}, {})", wgsl(b)),
            }
        }
        Node::Bin(op, a, b) => {
            let sign = match op {
                Op::Add => "+",
                Op::Sub => "-",
                Op::Mul => "*",
                _ => "/",
            };
            format!("({} {sign} {})", wgsl(a), wgsl(b))
        }
        Node::Call(f, args) => {
            let name = match f {
                Fun::Sin => "sin",
                Fun::Cos => "cos",
                Fun::Tan => "tan",
                Fun::Exp => "exp",
                Fun::Log => "log",
                Fun::Sqrt => "sqrt",
                Fun::Abs => "abs",
                Fun::Min => "min",
                Fun::Max => "max",
            };
            let args: Vec<String> = args.iter().map(wgsl).collect();
            format!("{name}({})", args.join(", "))
        }
    }
}

fn eval(n: &Node, x: &[Dual; 3]) -> Dual {
    match n {
        Node::Num(v) => Dual::constant(*v),
        Node::Var(i) => x[*i],
        Node::Neg(a) => -eval(a, x),
        Node::Bin(op, a, b) => {
            let (a, b) = (eval(a, x), eval(b, x));
            match op {
                Op::Add => a + b,
                Op::Sub => a - b,
                Op::Mul => a * b,
                Op::Div => a / b,
                Op::Pow => a.pow(b),
            }
        }
        Node::Call(f, args) => {
            let a = args
                .first()
                .map(|a| eval(a, x))
                .unwrap_or(Dual::constant(0.0));
            match f {
                Fun::Sin => a.sin(),
                Fun::Cos => a.cos(),
                Fun::Tan => a.tan(),
                Fun::Exp => a.exp(),
                Fun::Log => a.ln(),
                Fun::Sqrt => a.sqrt(),
                Fun::Abs => a.abs(),
                Fun::Min | Fun::Max => {
                    let b = args.get(1).map(|b| eval(b, x)).unwrap_or(a);
                    if *f == Fun::Min { a.min(b) } else { a.max(b) }
                }
            }
        }
    }
}

impl Parser<'_> {
    fn error(&self, message: &str) -> FormulaError {
        FormulaError {
            position: self.i.min(self.s.len()),
            message: message.to_string(),
        }
    }

    fn skip(&mut self) {
        while self.i < self.s.len() && self.s[self.i].is_ascii_whitespace() {
            self.i += 1;
        }
    }

    fn peek(&mut self) -> Option<u8> {
        self.skip();
        self.s.get(self.i).copied()
    }

    fn enter(&mut self) -> Result<(), FormulaError> {
        self.depth += 1;
        if self.depth > MAX_DEPTH {
            return Err(self.error("the formula is nested too deeply"));
        }
        Ok(())
    }

    fn expr(&mut self) -> Result<Node, FormulaError> {
        self.enter()?;
        let mut left = self.term()?;
        while let Some(c @ (b'+' | b'-')) = self.peek() {
            self.i += 1;
            let right = self.term()?;
            let op = if c == b'+' { Op::Add } else { Op::Sub };
            left = Node::Bin(op, Box::new(left), Box::new(right));
        }
        self.depth -= 1;
        Ok(left)
    }

    fn term(&mut self) -> Result<Node, FormulaError> {
        let mut left = self.unary()?;
        while let Some(c @ (b'*' | b'/')) = self.peek() {
            self.i += 1;
            let right = self.unary()?;
            let op = if c == b'*' { Op::Mul } else { Op::Div };
            left = Node::Bin(op, Box::new(left), Box::new(right));
        }
        Ok(left)
    }

    fn unary(&mut self) -> Result<Node, FormulaError> {
        self.enter()?;
        let node = match self.peek() {
            Some(b'-') => {
                self.i += 1;
                Node::Neg(Box::new(self.unary()?))
            }
            Some(b'+') => {
                self.i += 1;
                self.unary()?
            }
            _ => self.power()?,
        };
        self.depth -= 1;
        Ok(node)
    }

    fn power(&mut self) -> Result<Node, FormulaError> {
        let base = self.atom()?;
        if self.peek() == Some(b'^') {
            self.i += 1;
            let exponent = self.unary()?;
            return Ok(Node::Bin(Op::Pow, Box::new(base), Box::new(exponent)));
        }
        Ok(base)
    }

    fn atom(&mut self) -> Result<Node, FormulaError> {
        match self.peek() {
            None => Err(self.error("the formula ends where a value is expected")),
            Some(b'(') => {
                self.i += 1;
                let e = self.expr()?;
                if self.peek() != Some(b')') {
                    return Err(self.error("a closing parenthesis is missing"));
                }
                self.i += 1;
                Ok(e)
            }
            Some(c) if c.is_ascii_digit() || c == b'.' => self.number(),
            Some(c) if c.is_ascii_alphabetic() => self.name(),
            Some(_) => Err(self.error("unexpected character")),
        }
    }

    fn number(&mut self) -> Result<Node, FormulaError> {
        let start = self.i;
        while self.i < self.s.len() && (self.s[self.i].is_ascii_digit() || self.s[self.i] == b'.') {
            self.i += 1;
        }
        if self.i < self.s.len() && (self.s[self.i] == b'e' || self.s[self.i] == b'E') {
            let mark = self.i;
            self.i += 1;
            if self.i < self.s.len() && (self.s[self.i] == b'+' || self.s[self.i] == b'-') {
                self.i += 1;
            }
            let digits = self.i;
            while self.i < self.s.len() && self.s[self.i].is_ascii_digit() {
                self.i += 1;
            }
            if self.i == digits {
                self.i = mark;
            }
        }
        let text = std::str::from_utf8(&self.s[start..self.i]).unwrap_or("");
        text.parse::<f64>()
            .ok()
            .filter(|v| v.is_finite())
            .map(Node::Num)
            .ok_or(FormulaError {
                position: start,
                message: format!("{text} is not a number"),
            })
    }

    fn name(&mut self) -> Result<Node, FormulaError> {
        let start = self.i;
        while self.i < self.s.len() && self.s[self.i].is_ascii_alphanumeric() {
            self.i += 1;
        }
        let name = std::str::from_utf8(&self.s[start..self.i]).unwrap_or("");
        let at = |message: String| FormulaError {
            position: start,
            message,
        };
        match name {
            "X" => return Ok(Node::Var(0)),
            "Y" => return Ok(Node::Var(1)),
            "Z" => return Ok(Node::Var(2)),
            "pi" => return Ok(Node::Num(std::f64::consts::PI)),
            "x" | "y" | "z" => {
                return Err(at(format!(
                    "use {} (the phase angle 2π{name}/L{name}), not {name}",
                    name.to_ascii_uppercase()
                )));
            }
            _ => {}
        }
        let Some((fun, arity)) = Fun::of(name) else {
            return Err(at(format!(
                "unknown name {name}: use X, Y, Z, pi and sin cos tan exp log sqrt abs min max"
            )));
        };
        if self.peek() != Some(b'(') {
            return Err(self.error(&format!("{name} needs its argument in parentheses")));
        }
        self.i += 1;
        self.enter()?;
        let mut args = vec![self.expr()?];
        while self.peek() == Some(b',') {
            self.i += 1;
            args.push(self.expr()?);
        }
        if self.peek() != Some(b')') {
            return Err(self.error("a closing parenthesis is missing"));
        }
        self.i += 1;
        self.depth -= 1;
        if args.len() != arity {
            return Err(at(format!(
                "{name} takes {arity} argument{}, not {}",
                if arity == 1 { "" } else { "s" },
                args.len()
            )));
        }
        Ok(Node::Call(fun, args))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn at(f: &Formula, p: [f64; 3]) -> f64 {
        f.eval([Dual::var(p[0], 0), Dual::var(p[1], 1), Dual::var(p[2], 2)])
            .v
    }

    /// Invariant: precedence and associativity are the usual ones
    /// (power before sign before product before sum, power to the right).
    /// A parser that read `-X^2` as `(-X)^2` or `2^3^2` as 64 gives a
    /// different surface without any error; only this test looks.
    #[test]
    fn precedence_is_the_usual_one() {
        let p = [2.0, 3.0, 0.5];
        let cases = [
            ("-X^2", -4.0),
            ("2^3^2", 512.0),
            ("1 + 2 * 3", 7.0),
            ("(1 + 2) * 3", 9.0),
            ("X - Y - Z", -1.5),
            ("Y / X / Z", 3.0),
            ("min(X, Y) + max(X, Z)", 4.0),
            ("2e-1 * 10 + pi - pi", 2.0),
            ("sqrt(abs(-16))", 4.0),
        ];
        for (text, want) in cases {
            let f = Formula::parse(text).unwrap();
            assert!((at(&f, p) - want).abs() < 1e-12, "{text}: {}", at(&f, p));
        }
    }

    /// Invariant: a bad formula is refused with a message and the place,
    /// never parsed into something else. Silent acceptance of `x` (the
    /// physical coordinate) instead of `X` is the likely user slip.
    #[test]
    fn bad_formulas_are_refused_with_the_place() {
        for (text, pos, word) in [
            ("sin(X", 5, "parenthesis"),
            ("sin X", 4, "parentheses"),
            ("x + Y", 0, "use X"),
            ("foo(X)", 0, "unknown name"),
            ("min(X)", 0, "2 arguments"),
            ("X +", 3, "ends"),
            ("X Y", 2, "after the end"),
            ("X + # Y", 4, "unexpected character"),
        ] {
            let e = Formula::parse(text).unwrap_err();
            assert_eq!(e.position, pos, "{text}: {e}");
            assert!(e.message.contains(word), "{text}: {e}");
        }
        let deep = format!("{}X{}", "(".repeat(100), ")".repeat(100));
        assert!(
            Formula::parse(&deep)
                .unwrap_err()
                .message
                .contains("deeply")
        );
        assert!(Formula::parse(&"X+".repeat(3000)).is_err());
    }
}
