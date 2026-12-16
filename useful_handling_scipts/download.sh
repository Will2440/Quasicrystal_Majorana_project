download_bp() {
    if (( $# < 1 || $# > 2 )); then
        printf 'Usage: download_bp ABSOLUTE_REMOTE_PATH [LOCAL_DESTINATION_DIR]\n' >&2
        return 2
    fi

    local remote_path destination
    remote_path=$1
    destination=${2:-.}

    if [[ "$remote_path" != /* ]]; then
        printf 'Remote path must be absolute: %s\n' "$remote_path" >&2
        return 2
    fi

    while [[ "$remote_path" != "/" && "$remote_path" == */ ]]; do
        remote_path=${remote_path%/}
    done

    command -v rsync >/dev/null 2>&1 || {
        printf 'rsync is not installed locally.\n' >&2
        return 1
    }
    ssh bp1-acrc 'command -v rsync >/dev/null 2>&1' || {
        printf 'rsync is not available on Blue Pebble.\n' >&2
        return 1
    }

    mkdir -p -- "$destination" || {
        printf 'Could not create destination: %s\n' "$destination" >&2
        return 1
    }

    rsync -a --human-readable --info=progress2 --partial --protect-args \
        -e ssh -- "bp1-acrc:$remote_path" "$destination/"
}