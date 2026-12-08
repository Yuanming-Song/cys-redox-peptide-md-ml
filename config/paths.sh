# Source from the repository root (or with CYS_REPO set):  source config/paths.sh
# Exports CYS_REPO and the settings in config/paths.yml / config/paths.local.yml as CYS_<KEY>.
_cys_here="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export CYS_REPO="$(cd "${_cys_here}/.." && pwd)"
_cys_read() {  # _cys_read <file> <key>
  [ -f "$1" ] || return 0
  sed -n "s/^$2:[[:space:]]*\"\{0,1\}\([^\"#]*\)\"\{0,1\}.*$/\1/p" "$1" | head -1 | sed 's/[[:space:]]*$//'
}
for _k in slurm_account r_libs conda_sh conda_env vmd martinize charmm_toppar gmx md_modules martinize_python r_module; do
  _v="$(_cys_read "${_cys_here}/paths.local.yml" ${_k})"
  [ -n "${_v}" ] || _v="$(_cys_read "${_cys_here}/paths.yml" ${_k})"
  _n="CYS_$(echo ${_k} | tr '[:lower:]' '[:upper:]')"
  [ -n "${!_n:-}" ] || export ${_n}="${_v}"
done
unset _k _v _n _cys_here
