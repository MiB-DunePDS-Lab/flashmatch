# Helpers shared by the study scripts. Source it, don't run it:  source "$REPO/studies/lib.sh"
#
# Parallel job pool, at most N jobs at a time:
#   pool_init N
#   pool_run CMD ARG...    CMD can be a function of the calling script
#   pool_wait              returns 1 if any job failed
# Bash 3.2 (macOS) has no `wait -n`, so a full pool waits for its oldest job, not for the first to end.

pool_init() {
  _POOL_MAX=$1
  _POOL_PIDS=()
  _POOL_STATUS=0
}

pool_run() {
  "$@" &
  _POOL_PIDS+=($!)
  if [ ${#_POOL_PIDS[@]} -ge "$_POOL_MAX" ]; then
    wait "${_POOL_PIDS[0]}" || _POOL_STATUS=1
    _POOL_PIDS=("${_POOL_PIDS[@]:1}")
  fi
}

pool_wait() {
  local pid
  for pid in ${_POOL_PIDS[@]+"${_POOL_PIDS[@]}"}; do
    wait "$pid" || _POOL_STATUS=1
  done
  _POOL_PIDS=()
  return $_POOL_STATUS
}
