//! EF5's control file. Names of blocks and keys don't depend on case.

use crate::fail;
use std::fs;

pub struct Block {
    /// Its kind and name in lower case, such as `gauge g0`.
    pub name: String,
    entries: Vec<(String, String)>,
}

pub struct Control {
    pub blocks: Vec<Block>,
}

impl Control {
    pub fn read(name: &str) -> Control {
        let text = match fs::read_to_string(name) {
            Ok(text) => text,
            Err(_) => fail(&format!("can't read {name}")),
        };
        let mut blocks: Vec<Block> = Vec::new();
        for line in text.lines() {
            let mut line = line.split('#').next().unwrap_or("").trim();
            if let Some(rest) = line.strip_prefix('[') {
                let (name, rest) = rest.split_once(']').unwrap_or((rest, ""));
                blocks.push(Block { name: name.trim().to_ascii_lowercase(), entries: Vec::new() });
                line = rest;
            }
            for word in line.split_whitespace() {
                if let (Some((key, value)), Some(block)) = (word.split_once('='), blocks.last_mut()) {
                    block.entries.push((key.to_ascii_lowercase(), value.to_string()));
                }
            }
        }
        Control { blocks }
    }

    pub fn block(&self, kind: &str, name: &str) -> &Block {
        let name = format!("{kind} {}", name.to_ascii_lowercase());
        match self.blocks.iter().find(|block| block.name == name.trim_end()) {
            Some(block) => block,
            None => fail(&format!("the control file has no [{name}]")),
        }
    }
}

impl Block {
    /// It is empty if the key is missing.
    pub fn get(&self, key: &str) -> &str {
        match self.entries.iter().find(|entry| entry.0 == key) {
            Some(entry) => &entry.1,
            None => "",
        }
    }

    pub fn all<'a>(&'a self, key: &'a str) -> impl Iterator<Item = &'a str> + 'a {
        self.entries.iter().filter(move |entry| entry.0 == key).map(|entry| entry.1.as_str())
    }

    pub fn need(&self, key: &str) -> &str {
        let value = self.get(key);
        if value.is_empty() {
            fail(&format!("[{}] has no {key}", self.name));
        }
        value
    }

    pub fn number(&self, key: &str) -> f32 {
        match self.need(key).parse::<f64>() {
            Ok(number) => number as f32,
            Err(_) => fail(&format!("[{}] has a bad {key}", self.name)),
        }
    }
}
