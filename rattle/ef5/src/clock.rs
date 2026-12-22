//! Times in UTC, as seconds since 1970.

use crate::fail;

#[derive(Clone, Copy)]
pub struct Every {
    count: i64,
    unit: u8,
}

impl Every {
    /// Reads a time step such as `2u`, `1m` or `h`.
    pub fn parse(text: &str) -> Every {
        let digits = text.bytes().take_while(|b| b.is_ascii_digit()).count();
        let count = if digits == 0 { Ok(1) } else { text[..digits].parse() };
        match (count, text.as_bytes().get(digits)) {
            (Ok(count), Some(&unit)) if b"ymdhus".contains(&unit) => Every { count, unit },
            _ => fail(&format!("{text} is not a time step")),
        }
    }

    pub fn seconds(self) -> i64 {
        let unit = match self.unit {
            b'y' => 365 * 86400,
            b'm' => 30 * 86400,
            b'd' => 86400,
            b'h' => 3600,
            b'u' => 60,
            _ => 1,
        };
        self.count * unit
    }

    /// A month or a year goes by the calendar.
    pub fn after(self, time: i64) -> i64 {
        let months = match self.unit {
            b'y' => 12 * self.count,
            b'm' => self.count,
            _ => return time + self.seconds(),
        };
        let (year, month, day) = date(time.div_euclid(86400));
        let month = year * 12 + month - 1 + months;
        let start = days(month.div_euclid(12), month.rem_euclid(12) + 1, 1);
        (start + day - 1) * 86400 + time.rem_euclid(86400)
    }
}

/// The days from 1970-01-01 to a date of the Gregorian calendar.
fn days(year: i64, month: i64, day: i64) -> i64 {
    // Years start in March, so that a leap day is the last one
    let year = if month <= 2 { year - 1 } else { year };
    let of_year = (153 * ((month + 9) % 12) + 2) / 5 + day - 1;
    let of_era = year.rem_euclid(400);
    year.div_euclid(400) * 146097 + of_era * 365 + of_era / 4 - of_era / 100 + of_year - 719468
}

/// The year, month and day.
fn date(days: i64) -> (i64, i64, i64) {
    let days = days + 719468;
    let (era, day) = (days.div_euclid(146097), days.rem_euclid(146097));
    let year = (day - day / 1460 + day / 36524 - day / 146096) / 365;
    let of_year = day - (365 * year + year / 4 - year / 100);
    let month = (5 * of_year + 2) / 153;
    let day = of_year - (153 * month + 2) / 5 + 1;
    let month = if month < 10 { month + 3 } else { month - 9 };
    (year + era * 400 + if month <= 2 { 1 } else { 0 }, month, day)
}

/// Reads `YYYYMMDDHHUU`, and the seconds if they are there.
pub fn parse(text: &str) -> i64 {
    let part = |from: usize, to: usize| match text.get(from..to).map(|digits| digits.parse::<i64>()) {
        Some(Ok(number)) => number,
        _ => fail(&format!("{text} is not a time")),
    };
    let seconds = if text.len() >= 14 { part(12, 14) } else { 0 };
    days(part(0, 4), part(4, 6), part(6, 8)) * 86400 + part(8, 10) * 3600 + part(10, 12) * 60 + seconds
}

/// Replaces the first `YYYY`, `MM`, `DD`, `HH`, `UU` and `SS` of a file's name.
pub fn dated(name: &str, time: i64) -> String {
    let (year, month, day) = date(time.div_euclid(86400));
    let second = time.rem_euclid(86400);
    let parts = [
        (name.find("YYYY"), format!("{year:04}")),
        (name.find("MM"), format!("{month:02}")),
        (name.find("DD"), format!("{day:02}")),
        (name.find("HH"), format!("{:02}", second / 3600)),
        (name.find("UU"), format!("{:02}", second / 60 % 60)),
        (name.find("SS"), format!("{:02}", second % 60)),
    ];
    let mut out = name.to_string();
    for (place, digits) in &parts {
        if let Some(start) = *place {
            out.replace_range(start..start + digits.len(), digits);
        }
    }
    out
}
