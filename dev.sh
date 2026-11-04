#!/usr/bin/env bash
# dev.sh — manage this repository's devcontainer with a single script.
#
#   ./dev.sh up                create/start the container (idempotent)
#   ./dev.sh status            show this repository's container(s)
#   ./dev.sh stop              stop, keeping state (docker stop)
#   ./dev.sh down [--volumes]  stop and remove; --volumes also removes volumes (dind etc.)
#   ./dev.sh restart           down + up in one step
#   ./dev.sh exec [command]    run a command inside; no arguments — interactive shell
#
# Containers are found by the devcontainer.local_folder label set to this
# repo path, so the container name never needs to be known.

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
LABEL="devcontainer.local_folder=$REPO_ROOT"

# devcontainer CLI: from PATH, or the local install without global npm
dc() {
  if command -v devcontainer >/dev/null 2>&1; then
    devcontainer "$@"
  else
    "$HOME/.local/devcontainers-cli/node_modules/.bin/devcontainer" "$@"
  fi
}

usage() {
  sed -n '/^# dev.sh/,/^# repo path/p' "$0" | sed 's/^#\{1,\} \?//'
}

cmd_up() {
  dc up --workspace-folder "$REPO_ROOT"
  echo
  echo "Connect:     $0 exec           # shell inside"
  echo "             $0 exec <command> # one-shot command"
}

cmd_status() {
  local rows
  rows="$(docker ps -a --filter "label=$LABEL" --format '{{.Names}}\t{{.Status}}\t{{.ID}}')"
  if [ -z "$rows" ]; then
    echo "No devcontainer exists for $REPO_ROOT. Run: $0 up"
  else
    echo "Devcontainer for $REPO_ROOT:"
    printf 'NAME\tSTATUS\tID\n%s\n' "$rows"
  fi
}

cmd_stop() {
  local ids
  ids="$(docker ps -q --filter "label=$LABEL")"
  if [ -z "$ids" ]; then
    echo "No running devcontainer for $REPO_ROOT."
    return 0
  fi
  # shellcheck disable=SC2086
  docker stop $ids
}

cmd_down() {
  local ids volumes="" rm_volumes=0
  [ "${1:-}" = "--volumes" ] && rm_volumes=1

  ids="$(docker ps -aq --filter "label=$LABEL")"
  if [ -z "$ids" ]; then
    echo "No devcontainer exists for $REPO_ROOT."
    return 0
  fi

  if [ "$rm_volumes" = 1 ]; then
    volumes="$(docker inspect -f '{{range .Mounts}}{{if eq .Type "volume"}}{{.Name}}
{{end}}{{end}}' $ids | sort -u)"
  fi

  # shellcheck disable=SC2086
  docker rm -f $ids

  if [ "$rm_volumes" = 1 ] && [ -n "$volumes" ]; then
    # shellcheck disable=SC2086
    docker volume rm $volumes
  fi
}

cmd_restart() {
  cmd_down
  cmd_up
}

cmd_exec() {
  if [ $# -eq 0 ]; then
    dc exec --workspace-folder "$REPO_ROOT" bash
  else
    dc exec --workspace-folder "$REPO_ROOT" "$@"
  fi
}

case "${1:-}" in
  up)      cmd_up ;;
  status)  cmd_status ;;
  stop)    cmd_stop ;;
  down)    cmd_down "${2:-}" ;;
  restart) cmd_restart ;;
  exec)    shift; cmd_exec "$@" ;;
  *)       usage; exit 1 ;;
esac
