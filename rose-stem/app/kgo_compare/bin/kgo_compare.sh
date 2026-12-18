#!/usr/bin/env bash
# -----------------------------------------------------------------------------
# (C) Crown copyright Met Office. All rights reserved.
# The file LICENCE, distributed with this code, contains details of the terms
# under which the code may be used.
# -----------------------------------------------------------------------------
# Some content in this file was generated or refactored with assistance from
# - Met Office GitHub Copilot (VS Code, Copilot SDK) (Agent-selected-model); PR #1022

set -eou pipefail

readonly VALID_MODES=("um2lfric" "lfric2um" "scintelapi")

usage(){
    printf "%-s\n" "Usage: ${0##*/} [MODE]
    For use during a cylc workflow, running a rose app.
    This task must set KGO_DIR and SUITE_DIR environment variables, as well as CYLC_TASK_NAME
    Runs a kgo comparison, determined by the mode.
    Populates a rose-ana.db SQLite database file with the results if kgo-database=.true. in ~/.metomi/rose.conf

    Required Option:
        - MODE, which type of kgo comparison to run. Accepted are: ${VALID_MODES[*]}
          Can be given as an argument or via the MODE environment variable. The argument takes precedence."
}

exit_message() { printf "Error: %s\n" "$1" >&2; usage; exit 1; }

mode="${1:-${MODE:-}}"
[[ -n "$mode" ]] || { usage; exit 1; }

valid=false
for m in "${VALID_MODES[@]}"; do
    [[ "$m" == "$mode" ]] && valid=true && break
done
[[ "$valid" == true ]] || exit_message "invalid mode '$mode'"

# Read required environment variables, printing usage if any are missing
for var in KGO_DIR SUITE_DIR CYLC_TASK_NAME; do
    [[ -n "${!var:-}" ]] || exit_message "$var is not set"
done

comparison_status=0
case "$mode" in
    um2lfric)
        # Exclude Mesh2d variable as this is a randomised integer created by XIOS
        kgo_file="$KGO_DIR/checkpoint_um2lfric_000001.nc"
        suite_file="$SUITE_DIR/checkpoint_um2lfric_000001.nc"
        nccmp -Fdf --var-diff-count=1 --exclude=Mesh2d "$kgo_file" "$suite_file" || comparison_status=$?
        ;;
    lfric2um)
        kgo_file="$KGO_DIR/output.dump"
        suite_file="$SUITE_DIR/output.dump"
        mule-cumf --fail-if-differ "$kgo_file" "$suite_file" || comparison_status=$?
        ;;
    scintelapi)
        # Exclude Mesh2d variable as this is a randomised integer created by XIOS
        kgo_file="$KGO_DIR/target_dump.nc"
        suite_file="$SUITE_DIR/target_dump.nc"
        nccmp -Fdmf --var-diff-count=1 --exclude=Mesh2d "$kgo_file" "$suite_file" || comparison_status=$?
        ;;
esac

# Check whether kgo-database is set to .true. in the [rose-ana] section of the user's rose.conf, defaulting to false
kgo_database=false
rose_conf="$HOME/.metomi/rose.conf"
if [[ -f "$rose_conf" ]]; then
    kgo_database_value=$(awk -F= '
        /^\[/ { section = $0; gsub(/[[:space:]]/, "", section) }
        { key = $1; gsub(/[[:space:]]/, "", key) }
        section == "[rose-ana]" && key == "kgo-database" { gsub(/[[:space:]]/, "", $2); value = $2 }
        END { print value }
    ' "$rose_conf")
    [[ "$kgo_database_value" == ".true." ]] && kgo_database=true
fi

if [[ "$kgo_database" == false ]]; then
    exit "$comparison_status"
fi

# Replicate the rose-ana comparisons database, in the workflow log directory
db_file="${CYLC_WORKFLOW_RUN_DIR:-$(dirname "$SUITE_DIR")}/log/rose-ana-comparisons.db"
if [[ "$comparison_status" -eq 0 ]]; then
    status=" OK "
else
    status=" FAIL "
fi

# Double any single quotes so values are safe inside SQL string literals
sql_quote(){ printf "'%s'" "${1//\'/\'\'}"; }

# Tasks run in parallel, so serialise access with a lock file as rose-ana does.
# The sqlite busy timeout makes it wait for locks held by other writers (e.g. rose-ana itself)
(
    flock 9
    sqlite3 -cmd ".timeout 120000" "$db_file" "
        CREATE TABLE IF NOT EXISTS comparisons (
            comp_task TEXT,
            kgo_file TEXT,
            suite_file TEXT,
            status TEXT,
            comparison TEXT,
            PRIMARY KEY(comp_task));
        CREATE TABLE IF NOT EXISTS tasks (
            task_name TEXT,
            completed INT,
            PRIMARY KEY(task_name));
        INSERT OR REPLACE INTO comparisons VALUES (
            $(sql_quote "$CYLC_TASK_NAME"), $(sql_quote "$kgo_file"), $(sql_quote "$suite_file"),
            $(sql_quote "$status"), $(sql_quote "$mode"));
        INSERT OR REPLACE INTO tasks VALUES ($(sql_quote "$CYLC_TASK_NAME"), 0);"
) 9>"$db_file.lock"

exit "$comparison_status"


