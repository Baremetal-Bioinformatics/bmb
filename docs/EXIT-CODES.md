# bmb exit codes

| Code | Non-shim commands | `bmb verify` |
| --- | --- | --- |
| 0 | Command succeeded or a requested comparison passed. | PASS. The comparison passed, or the requested verify utility succeeded. |
| 1 | Runtime failure, failed gate or comparison mismatch. | FAIL. The comparison completed and found a mismatch, or the report seal was invalid. |
| 2 | Command-line usage error from clap. | ERROR. A usable comparison or report could not be produced. Also used for clap usage errors. |
| 3 | Input rejected during preflight, for example a missing or unreadable file, invalid sample name, incomplete reference or invalid BED. | |
| 4 | Environment or resource failure, for example an unavailable required accelerator, missing DeepVariant model or known memory limit. | |

Commands emit 3 or 4 where they can establish the cause. Other errors from a processing stage use 1. The germline and RNA pipeline summaries record the same code returned to the caller. The operating system or shell can report additional statuses when a process is terminated.

`bmb bench` reports comparison PASS as 0, and comparison FAIL or an execution error as 1. The result in benchmark evidence retains the comparison verdict. Invocations under a reference tool name through a shim follow that tool’s conventions.
