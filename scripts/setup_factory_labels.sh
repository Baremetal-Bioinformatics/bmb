#!/usr/bin/env bash
# Create or update the GitHub label taxonomy used by the bmb agent software factory.
# Usage: scripts/setup_factory_labels.sh [owner/repo]
set -euo pipefail

repo="${1:-Baremetal-Bioinformatics/bmb}"

create_label() {
  local name="$1" color="$2" desc="$3"
  gh label create "$name" --repo "$repo" --color "$color" --description "$desc" --force
}

create_label "needs-triage"    "d4c5f9" "Maintainer needs to evaluate this issue"
create_label "needs-info"      "fbca04" "Waiting on reporter for more information"
create_label "ready-for-agent" "0e8a16" "Fully specified and vetted for an autonomous coding agent"
create_label "ready-for-human" "1d76db" "Requires human design or implementation"
create_label "needs-metal"     "5319e7" "Requires Apple Silicon / Metal GPU execution (local Mac worker)"
create_label "agent:plan"      "c2e0c6" "Request a read-only implementation plan comment from an agent"
create_label "agent:claude"    "d97706" "Route this task to Claude Code"
create_label "agent:codex"     "0f766e" "Route this task to OpenAI Codex"
create_label "agent:gemini"    "2563eb" "Route this task to Google Gemini CLI"
create_label "agent:running"   "fef2c0" "Currently claimed and running in the agent factory"
create_label "agent:review"    "006b75" "Draft PR opened by an agent; awaiting maintainer review"
create_label "needs-human"     "b60205" "Agent run failed or hit a blocker; needs maintainer attention"
create_label "wontfix"         "cfd3d7" "Will not be actioned"

echo "Labels synchronized on $repo."
