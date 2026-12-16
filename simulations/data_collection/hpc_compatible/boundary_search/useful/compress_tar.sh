
make_tar_gz() (
    set -o pipefail

    if (( $# != 1 )); then
        printf 'Usage: boundary_tar_gz FOLDER\n' >&2
        return 2
    fi

    local source_dir parent_dir folder_name archive_path temp_archive
    source_dir=$(cd -- "$1" && pwd -P) || {
        printf 'Folder not found: %s\n' "$1" >&2
        return 1
    }

    parent_dir=$(dirname -- "$source_dir")
    folder_name=$(basename -- "$source_dir")
    archive_path="$parent_dir/$folder_name.tar.gz"
    [[ ! -e "$archive_path" ]] || {
        printf 'Archive already exists: %s\n' "$archive_path" >&2
        return 1
    }
    temp_archive=$(mktemp "$parent_dir/.${folder_name}.tar.gz.tmp.XXXXXX") || return 1
    trap 'rm -f -- "$temp_archive"' EXIT

    if ! tar -C "$parent_dir" -cf - -- "$folder_name" |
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

# make_tar() (
#     if (( $# != 1 )); then
#         printf 'Usage: make_tar FOLDER\n' >&2
#         return 2
#     fi

#     local source_dir parent_dir folder_name archive_path temp_archive
#     source_dir=$(cd -- "$1" && pwd -P) || {
#         printf 'Folder not found: %s\n' "$1" >&2
#         return 1
#     }

#     parent_dir=$(dirname -- "$source_dir")
#     folder_name=$(basename -- "$source_dir")
#     archive_path="$parent_dir/$folder_name.tar"
#     [[ ! -e "$archive_path" ]] || {
#         printf 'Archive already exists: %s\n' "$archive_path" >&2
#         return 1
#     }
#     temp_archive=$(mktemp "$parent_dir/.${folder_name}.tar.tmp.XXXXXX") || return 1
#     trap 'rm -f -- "$temp_archive"' EXIT

#     if ! tar -C "$parent_dir" -cf "$temp_archive" -- "$folder_name"; then
#         printf 'Archive creation failed.\n' >&2
#         return 1
#     fi
#     [[ ! -e "$archive_path" ]] || {
#         printf 'Archive appeared during creation: %s\n' "$archive_path" >&2
#         return 1
#     }
#     mv -T -- "$temp_archive" "$archive_path" || return 1
#     printf 'Archive created: %s\n' "$archive_path"
# )


make_tar() (
    set -o pipefail

    if (( $# != 1 )); then
        printf 'Usage: make_tar FOLDER\n' >&2
        return 2
    fi

    local source_dir parent_dir folder_name archive_path temp_archive
    local source_bytes entry_count estimated_total_bytes
    local tar_pid="" start_time current_bytes elapsed rate remaining eta
    local percent filled bar spaces eta_text

    source_dir=$(cd -- "$1" && pwd -P) || {
        printf 'Folder not found: %s\n' "$1" >&2
        return 1
    }

    parent_dir=$(dirname -- "$source_dir")
    folder_name=$(basename -- "$source_dir")
    archive_path="$parent_dir/$folder_name.tar"
    [[ ! -e "$archive_path" ]] || {
        printf 'Archive already exists: %s\n' "$archive_path" >&2
        return 1
    }

    source_bytes=$(du -sb -- "$source_dir" | cut -f1) || {
        printf 'Could not estimate folder size.\n' >&2
        return 1
    }
    entry_count=$(find "$source_dir" -printf '.' | wc -c) || {
        printf 'Could not count folder entries.\n' >&2
        return 1
    }
    estimated_total_bytes=$((source_bytes + entry_count * 1024 + 1024))

    temp_archive=$(mktemp "$parent_dir/.${folder_name}.tar.tmp.XXXXXX") || return 1

    cleanup() {
        if [[ -n "$tar_pid" ]]; then
            kill "$tar_pid" 2>/dev/null || :
            wait "$tar_pid" 2>/dev/null || :
        fi
        rm -f -- "$temp_archive"
    }
    trap cleanup EXIT

    tar -C "$parent_dir" -cf "$temp_archive" -- "$folder_name" &
    tar_pid=$!
    start_time=$SECONDS

    while kill -0 "$tar_pid" 2>/dev/null; do
        current_bytes=$(stat -c '%s' -- "$temp_archive") || {
            printf '\nCould not read archive progress.\n' >&2
            return 1
        }

        if [[ -t 2 ]]; then
            elapsed=$((SECONDS - start_time))
            percent=$((current_bytes * 100 / estimated_total_bytes))
            (( percent > 99 )) && percent=99
            filled=$((percent * 30 / 100))

            printf -v bar '%*s' "$filled" ''
            bar=${bar// /#}
            printf -v spaces '%*s' "$((30 - filled))" ''
            spaces=${spaces// /.}

            if (( elapsed > 0 )); then
                rate=$((current_bytes / elapsed))
            else
                rate=0
            fi

            if (( rate > 0 )); then
                remaining=$((estimated_total_bytes - current_bytes))
                (( remaining < 0 )) && remaining=0
                eta=$((remaining / rate))
                printf -v eta_text '%02d:%02d:%02d' \
                    "$((eta / 3600))" "$(((eta % 3600) / 60))" "$((eta % 60))"
            else
                eta_text='calculating'
            fi

            printf '\r[%s%s] %3d%%  %s B/s  ETA %s' \
                "$bar" "$spaces" "$percent" "$rate" "$eta_text" >&2
        fi

        sleep 1
    done

    if ! wait "$tar_pid"; then
        tar_pid=""
        printf '\nArchive creation failed.\n' >&2
        return 1
    fi
    tar_pid=""

    [[ ! -e "$archive_path" ]] || {
        printf '\nArchive appeared during creation: %s\n' "$archive_path" >&2
        return 1
    }
    mv -T -- "$temp_archive" "$archive_path" || return 1

    if [[ -t 2 ]]; then
        printf '\r[##############################] 100%%  Complete.                 \n' >&2
    fi
    printf 'Archive created: %s\n' "$archive_path"
)


make_gz() (
    if (( $# != 1 )); then
        printf 'Usage: make_gz FILE\n' >&2
        return 2
    fi

    local source_dir file_name source_file archive_path temp_archive

    source_dir=$(cd -- "$(dirname -- "$1")" && pwd -P) || {
        printf 'File not found: %s\n' "$1" >&2
        return 1
    }
    file_name=$(basename -- "$1")
    source_file="$source_dir/$file_name"

    [[ -f "$source_file" ]] || {
        printf 'Not a regular file: %s\n' "$1" >&2
        return 1
    }

    archive_path="$source_file.gz"
    [[ ! -e "$archive_path" && ! -L "$archive_path" ]] || {
        printf 'Archive already exists: %s\n' "$archive_path" >&2
        return 1
    }

    temp_archive=$(mktemp "$source_dir/.${file_name}.gz.tmp.XXXXXX") || return 1
    trap 'rm -f -- "$temp_archive"' EXIT

    if ! gzip -c -- "$source_file" > "$temp_archive"; then
        printf 'Compression failed.\n' >&2
        return 1
    fi

    [[ ! -e "$archive_path" && ! -L "$archive_path" ]] || {
        printf 'Archive appeared during compression: %s\n' "$archive_path" >&2
        return 1
    }

    mv -T -- "$temp_archive" "$archive_path" || return 1
    printf 'Compressed file created: %s\n' "$archive_path"
)