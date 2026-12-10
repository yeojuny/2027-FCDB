#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/.."
d="${FCDB_DATA_DIR:-data}"
mkdir -p "$d"
check_file() {
  local algo="$1" want="$2" path="$3" got
  if [[ "$algo" == md5 ]]; then
    if command -v md5sum >/dev/null 2>&1; then got="$(md5sum "$path" | awk '{print $1}')"
    else got="$(md5 -q "$path")"; fi
  else got="$(shasum -a "$algo" "$path" | awk '{print $1}')"; fi
  [[ "$got" == "$want" ]]
}
get() {
  local name="$1" url="$2" algo="$3" expected="$4" path
  path="$d/$name"
  if [[ -e "$path" ]]; then check_file "$algo" "$expected" "$path" || { echo "Existing file checksum failed: $name" >&2; return 1; }
  else
    curl --fail --location --retry 2 --output "$path.part" "$url"
    check_file "$algo" "$expected" "$path.part" || { echo "Checksum failed: $name" >&2; return 1; }
    mv "$path.part" "$path"
  fi
  printf 'Verified %s\n' "$name"
}
get 'Embryonic SMG Integrated.rds' 'https://ndownloader.figshare.com/files/25301927' md5 'a073748768b010b1afab5fa59b1826c4'
get 'Postnatal SMG Integrated.rds' 'https://ndownloader.figshare.com/files/25302002' md5 '274cfb81491e438b3f65ae33b506cdde'
get 'cSGO-Epithelial.h5ad' 'https://drive.usercontent.google.com/download?id=1FPocA6OwzSmuQ9JdVeHcbIf8fz65wpby&export=download&confirm=t' 256 '51d87d085aeabde2d3fb6de16364f757a3f3a869c4b059ff8ddae41fa0b965f9'
