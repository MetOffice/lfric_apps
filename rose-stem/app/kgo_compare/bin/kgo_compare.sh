#!/usr/bin/env bash
# -----------------------------------------------------------------------------
# (C) Crown copyright Met Office. All rights reserved.
# The file LICENCE, distributed with this code, contains details of the terms
# under which the code may be used.
# -----------------------------------------------------------------------------
# Some content in this file was generated or refactored with assistance from
# - Met Office GitHub Copilot (VS Code, Copilot SDK) (Agent-selected-model); PR #1022

set -eou pipefail

valid_modes="um2lfric lfric2um scintelapi"

usage(){
    printf "%-s\n" "Usage: ${0##*/} [MODE]
    For use during a cylc workflow, running a rose app.
    This task must set KGO_DIR and SUITE_DIR environment variables, as well as CYLC_TASK_NAME
    Runs a kgo comparison, determined by the mode.
    Populates a rose-ana.db sql file with the results if kgo-database=.true. in ~/.metomi/rose.conf

    Required Option:
        - MODE, which type of kgo comparison to run. Accepted are: ${valid_modes// /, }
          Can be given as an argument or via the MODE environment variable. The argument takes precedence."
}

if test -v 1; then
    mode=$1
elif test -v MODE; then
    mode=$MODE
else
    usage; exit 1
fi
[[ " $valid_modes " == *" $mode "* ]] || { printf "Error: invalid mode '%s'\n" "$mode" >&2; usage; exit 1; }

# Read required environment variables, printing usage if any are missing
for var in KGO_DIR SUITE_DIR CYLC_TASK_NAME; do
    test -v "$var" || { printf "Error: %s is not set\n" "$var" >&2; usage; exit 1; }
done
kgo_dir=$KGO_DIR
suite_dir=$SUITE_DIR
task_name=$CYLC_TASK_NAME


if [[ "$mode" == "um2lfric" ]]; then
    # Exclude Mesh2d variable as this is a randomised integer created by XIOS
    kgo_file="$kgo_dir/checkpoint_um2lfric_000001.nc"
    suite_file="$suite_dir/checkpoint_um2lfric_000001.nc"
    comparison_status=0
    nccmp -Fdf --var-diff-count=1 --exclude=Mesh2d "$kgo_file" "$suite_file" || comparison_status=$?
fi

if [[ "$mode" == "lfric2um" ]]; then
    kgo_file="$kgo_dir/output.dump"
    suite_file="$suite_dir/output.dump"
    comparison_status=0
    mule-cumf --fail-if-differ "$kgo_file" "$suite_file" || comparison_status=$?
fi

if [[ "$mode" == "scintelapi" ]]; then
    # Exclude Mesh2d variable as this is a randomised integer created by XIOS
    kgo_file="$kgo_dir/target_dump.nc"
    suite_file="$suite_dir/target_dump.nc"
    comparison_status=0
    nccmp -Fdmf --var-diff-count=1 --exclude=Mesh2d "$kgo_file" "$suite_file" || comparison_status=$?
fi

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
db_file="${CYLC_WORKFLOW_RUN_DIR:-$(dirname "$suite_dir")}/log/rose-ana-comparisons.db"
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
            $(sql_quote "$task_name"), $(sql_quote "$kgo_file"), $(sql_quote "$suite_file"),
            $(sql_quote "$status"), $(sql_quote "$mode"));
        INSERT OR REPLACE INTO tasks VALUES ($(sql_quote "$task_name"), 0);"
) 9>"$db_file.lock"

exit "$comparison_status"


