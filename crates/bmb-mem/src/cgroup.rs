use std::path::{Path, PathBuf};

fn limit_bytes(value: &str) -> Option<u64> {
    // v2 uses "max". v1 uses LONG_MAX rounded down to a page boundary.
    value.trim().parse().ok().filter(|&bytes| bytes < (1 << 60))
}

// mountinfo escapes spaces, tabs, newlines and backslashes in paths.
fn mount_path(field: &str) -> PathBuf {
    PathBuf::from(
        field
            .replace("\\040", " ")
            .replace("\\011", "\t")
            .replace("\\012", "\n")
            .replace("\\134", "\\"),
    )
}

pub(super) fn memory_limit(
    membership: &str,
    mounts: &str,
    mut read_file: impl FnMut(&Path) -> Option<String>,
) -> Option<u64> {
    let mut lowest = None;
    let mut consider = |bytes| {
        lowest = Some(lowest.map_or(bytes, |previous: u64| previous.min(bytes)));
    };
    for entry in membership.lines() {
        let mut parts = entry.splitn(3, ':');
        let (Some(_), Some(controllers), Some(group)) = (parts.next(), parts.next(), parts.next())
        else {
            continue;
        };
        let (fs, file) = if controllers.is_empty() {
            ("cgroup2", "memory.max")
        } else if controllers.split(',').any(|c| c == "memory") {
            ("cgroup", "memory.limit_in_bytes")
        } else {
            continue;
        };
        let group = Path::new(group);
        for line in mounts.lines() {
            let Some((fields, mount)) = line.split_once(" - ") else {
                continue;
            };
            let mut mount = mount.split_whitespace();
            if mount.next() != Some(fs) {
                continue;
            }
            if fs == "cgroup"
                && !mount
                    .nth(1)
                    .is_some_and(|options| options.split(',').any(|c| c == "memory"))
            {
                continue;
            }
            let mut fields = fields.split_whitespace().skip(3);
            let (Some(root), Some(point)) = (fields.next(), fields.next()) else {
                continue;
            };
            let (root, point) = (mount_path(root), mount_path(point));
            // Inside a cgroup namespace, a mount of an ancestor of the namespace
            // root shows a root of `/..` (or `/../..`). Its mount point is an
            // ancestor of this process's cgroup, so its own limit applies, but
            // the path below it is unknown. Roots like `/../other` are siblings.
            // Only when the process's own path stays inside its namespace (no
            // `..`) is such a mount provably one of its ancestors.
            let only_normal = |p: &Path| {
                p.components()
                    .all(|c| matches!(c, std::path::Component::Normal(_)))
            };
            let leaf = match group.strip_prefix(&root) {
                Ok(relative) if only_normal(relative) => point.join(relative),
                _ if root.components().nth(1).is_some()
                    && root
                        .components()
                        .skip(1)
                        .all(|c| c == std::path::Component::ParentDir)
                    && group.strip_prefix("/").is_ok_and(|g| only_normal(g)) =>
                {
                    point.clone()
                }
                _ => continue,
            };
            // v1 reports the inherited limit even when an ancestor is hidden.
            // v2 has no equivalent, so its walk is limited to visible ancestors.
            if fs == "cgroup"
                && let Some(stat) = read_file(&leaf.join("memory.stat"))
                && let Some(bytes) = stat
                    .lines()
                    .find_map(|line| limit_bytes(line.strip_prefix("hierarchical_memory_limit ")?))
            {
                consider(bytes);
            }
            for path in leaf.ancestors() {
                if let Some(bytes) = read_file(&path.join(file)).and_then(|v| limit_bytes(&v)) {
                    consider(bytes);
                }
                if path == point {
                    break;
                }
            }
        }
    }
    lowest
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_finite_limits_and_unlimited_sentinels() {
        assert_eq!(limit_bytes(" 137438953472\n"), Some(128 << 30));
        assert_eq!(limit_bytes("0"), Some(0));
        for value in [
            "max\n",
            "9223372036854771712",
            "18446744073709551615",
            "malformed",
        ] {
            assert_eq!(limit_bytes(value), None);
        }
    }

    #[test]
    fn v2_minimum_includes_ancestors_in_a_delegated_mount() {
        let limit = memory_limit(
            "0::/services/worker/jobs\n",
            r"25 21 0:23 /services /sys/fs/cgroup\040work rw - cgroup2 cgroup rw",
            |path| match path.to_str().unwrap() {
                "/sys/fs/cgroup work/worker/jobs/memory.max" => Some("max".into()),
                "/sys/fs/cgroup work/worker/memory.max" => Some((128u64 << 30).to_string()),
                "/sys/fs/cgroup work/memory.max" => Some((256u64 << 30).to_string()),
                _ => panic!("outside mount: {}", path.display()),
            },
        );
        assert_eq!(limit, Some(128 << 30));
    }

    #[test]
    fn v1_uses_the_inherited_limit_when_the_ancestor_is_hidden() {
        for (inherited, expected) in [
            ("137438953472", 128 << 30),
            ("549755813888", 256 << 30),
            ("9223372036854771712", 256 << 30),
            ("malformed", 256 << 30),
        ] {
            let limit = memory_limit(
                "5:memory:/containers/mine/worker\n",
                "2 1 0:24 /containers/mine /cg/mem rw - cgroup cgroup rw,memory",
                |path| match path.to_str().unwrap() {
                    "/cg/mem/worker/memory.limit_in_bytes" => Some((256u64 << 30).to_string()),
                    "/cg/mem/worker/memory.stat" => Some(format!(
                        "cache 0\nhierarchical_memory_limit {inherited}\nhierarchical_memsw_limit 0\n"
                    )),
                    _ => None,
                },
            );
            assert_eq!(limit, Some(expected), "memory.stat limit {inherited}");
        }
    }

    #[test]
    fn ignores_mounts_rooted_at_sibling_cgroups() {
        let limit = memory_limit(
            "0::/containers/mine\n",
            "1 0 0:23 /containers/mine /cg/mine rw - cgroup2 cgroup rw\n\
             2 0 0:23 /containers/other /cg/other rw - cgroup2 cgroup rw",
            |path| match path.to_str().unwrap() {
                "/cg/mine/memory.max" => Some((256u64 << 30).to_string()),
                _ if path.starts_with("/cg/other") => Some("1".into()),
                _ => None,
            },
        );
        assert_eq!(limit, Some(256 << 30));
    }

    #[test]
    fn reads_an_ancestor_mount_seen_from_inside_a_cgroup_namespace() {
        for fs in ["cgroup2 cgroup rw", "cgroup cgroup rw,memory"] {
            let (membership, file) = if fs.starts_with("cgroup2") {
                ("0::/\n", "/cg/memory.max")
            } else {
                ("5:memory:/\n", "/cg/memory.limit_in_bytes")
            };
            let limit = memory_limit(
                membership,
                &format!(
                    "1 0 0:23 /.. /cg rw - {fs}\n\
                     2 0 0:23 /../other /cg-other rw - {fs}"
                ),
                |path| match path.to_str().unwrap() {
                    p if p == file => Some((128u64 << 30).to_string()),
                    _ if path.starts_with("/cg-other") => Some("1".into()),
                    _ => None,
                },
            );
            assert_eq!(limit, Some(128 << 30), "{fs}");
        }
    }

    #[test]
    fn membership_outside_the_namespace_resolves_by_prefix_or_not_at_all() {
        let read = |path: &Path| match path.to_str().unwrap() {
            "/cg/worker/memory.max" => Some((1u64 << 30).to_string()),
            "/cg/memory.max" => Some((8u64 << 30).to_string()),
            _ => None,
        };
        let mounts = "1 0 0:23 /.. /cg rw - cgroup2 cgroup rw";
        // Below the mount root: the worker's own limit and the root's both apply.
        assert_eq!(memory_limit("0::/../worker\n", mounts, read), Some(1 << 30));
        // Outside the mount entirely: nothing applies.
        assert_eq!(memory_limit("0::/../../worker\n", mounts, read), None);
    }

    #[test]
    fn finds_v1_memory_mount_on_a_hybrid_system() {
        let limit = memory_limit(
            "8:cpu,cpuacct:/ignored\n5:memory:/containers/a\n0::/shadow\n",
            "1 0 0:23 / /cg rw - cgroup2 cgroup rw\n\
             2 1 0:24 / /cg/mem rw - cgroup cgroup rw,memory\n\
             3 1 0:25 / /cg/cpu rw - cgroup cgroup rw,cpu,cpuacct",
            |path| match path.to_str().unwrap() {
                "/cg/mem/containers/a/memory.limit_in_bytes" => Some((128u64 << 30).to_string()),
                "/cg/mem/containers/memory.limit_in_bytes" => Some("9223372036854771712".into()),
                _ => None,
            },
        );
        assert_eq!(limit, Some(128 << 30));
    }
}
