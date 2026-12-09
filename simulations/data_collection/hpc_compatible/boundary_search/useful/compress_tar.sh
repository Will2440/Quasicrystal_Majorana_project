
boundary_tar_gz() (
    if (( $# != 1 )); then
        printf 'Usage: boundary_tar_gz FOLDER\n' >&2
        return 2
    fi

    local source_dir parent_dir folder_name archive_path temp_archive total_bytes
    source_dir=$(cd -- "$1" && pwd -P) || {
        printf 'Folder not found: %s\n' "$1" >&2
        return 1
    }
    command -v pv >/dev/null 2>&1 || {
        printf 'pv is required for the progress bar; install/load pv and try again.\n' >&2
        return 1
    }

    parent_dir=$(dirname -- "$source_dir")
    folder_name=$(basename -- "$source_dir")
    archive_path="$parent_dir/$folder_name.tar.gz"
    [[ ! -e "$archive_path" ]] || {
        printf 'Archive already exists: %s\n' "$archive_path" >&2
        return 1
    }
    total_bytes=$(du -sb -- "$source_dir" | awk '{print $1}') || return 1
    temp_archive=$(mktemp "$parent_dir/.${folder_name}.tar.gz.tmp.XXXXXX") || return 1
    trap 'rm -f -- "$temp_archive"' EXIT

    if ! tar -C "$parent_dir" -cf - -- "$folder_name" |
        pv -p -t -e -r -b -s "$total_bytes" |
        gzip -c > "$temp_archive"; then
        printf 'Archive creation failed.\n' >&2
        return 1
    fi
    [[ ! -e "$archive_path" ]] || {
        printf 'Archive appeared during creation: %s\n' "$archive_path" >&2
        return 1
    }
    mv -T -- "$temp_archive" "$archive_path" || return 1
    printf 'Archive created: %s\n' "$archive_path"
)
