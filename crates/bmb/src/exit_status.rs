//! Shared CLI statuses. Verify and bench use the verification verdict contract.

use std::{fmt, io, process::ExitCode};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(u8)]
pub(crate) enum Status {
    Ok = 0,
    Runtime = 1,
    Input = 3,
    Environment = 4,
}

impl From<Status> for ExitCode {
    fn from(status: Status) -> Self {
        Self::from(status as u8)
    }
}

#[derive(Debug)]
pub(crate) struct Error {
    pub status: Status,
    pub message: String,
}

impl Error {
    pub fn input(error: impl fmt::Display) -> Self {
        Self {
            status: Status::Input,
            message: error.to_string(),
        }
    }

    pub fn environment(error: impl fmt::Display) -> Self {
        Self {
            status: Status::Environment,
            message: error.to_string(),
        }
    }
}

impl From<io::Error> for Error {
    fn from(error: io::Error) -> Self {
        let status = if error.kind() == io::ErrorKind::OutOfMemory {
            Status::Environment
        } else {
            Status::Runtime
        };
        Self {
            status,
            message: error.to_string(),
        }
    }
}
