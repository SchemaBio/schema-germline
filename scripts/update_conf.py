#!/usr/bin/env python3
"""Batch-update configuration values (such as container image tags) under conf/.

Examples:
    # List all container/docker images currently referenced under conf/
    python scripts/update_conf.py --list

    # Replace an exact value across all conf/*.json and conf/*.cfg files
    python scripts/update_conf.py schemabio/germline:v0.3.0 schemabio/germline:v0.3.1

    # Upgrade an image repo to a new tag regardless of its current tag
    python scripts/update_conf.py --image schemabio/germline:v0.3.1
    python scripts/update_conf.py --image schemabio/germline --tag v0.3.1

    # Update a specific task field across runtime.*.json (or selected files)
    python scripts/update_conf.py --task BwaAlign --field cpu --value 24 --files runtime.32C.json

    # Preview changes without modifying any files
    python scripts/update_conf.py schemabio/germline:v0.3.0 schemabio/germline:v0.3.1 --dry-run
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from dataclasses import dataclass
import json
from pathlib import Path
import re
import sys
from typing import Any


DEFAULT_CONF_DIR = Path(__file__).resolve().parent.parent / "conf"
QUOTED_STRING_RE = re.compile(r'"([^"\\]*(?:\\.[^"\\]*)*)"')


@dataclass
class ChangeRecord:
    file: Path
    location: str
    old_value: Any
    new_value: Any


def split_image_ref(image: str) -> tuple[str, str | None]:
    """Split a container image reference into (repository, tag).

    Handles registry ports such as ``localhost:5000/org/img:v1``.
    """
    last_slash = image.rfind("/")
    last_colon = image.rfind(":")
    if last_colon > last_slash:
        repo = image[:last_colon]
        tag = image[last_colon + 1 :]
        if repo and tag:
            return repo, tag
    return image, None


def detect_newline(raw: bytes) -> str:
    return "\r\n" if b"\r\n" in raw else "\n"


def read_text_with_newline(path: Path) -> tuple[str, str, bool]:
    raw = path.read_bytes()
    newline = detect_newline(raw)
    ends_with_newline = raw.endswith(b"\n")
    text = raw.decode("utf-8")
    return text.replace("\r\n", "\n"), newline, ends_with_newline


def write_text_with_newline(path: Path, text: str, newline: str, ends_with_newline: bool) -> None:
    normalized = text.replace("\r\n", "\n")
    if ends_with_newline and not normalized.endswith("\n"):
        normalized += "\n"
    elif not ends_with_newline and normalized.endswith("\n"):
        normalized = normalized[:-1]
    if newline != "\n":
        normalized = normalized.replace("\n", newline)
    path.write_bytes(normalized.encode("utf-8"))


def discover_conf_files(conf_dir: Path, selected_files: list[str] | None = None) -> list[Path]:
    if not conf_dir.is_dir():
        raise FileNotFoundError(f"Config directory not found: {conf_dir}")

    if selected_files:
        paths: list[Path] = []
        for item in selected_files:
            candidate = Path(item)
            if not candidate.is_absolute():
                candidate = conf_dir / item
            if not candidate.is_file():
                raise FileNotFoundError(f"Config file not found: {candidate}")
            paths.append(candidate)
        return sorted(set(paths))

    return sorted(
        p for p in conf_dir.iterdir() if p.is_file() and p.suffix in {".json", ".cfg"}
    )


def list_images(conf_dir: Path, selected_files: list[str] | None = None) -> dict[str, list[str]]:
    """Collect all container/docker image references in conf/."""
    images: dict[str, list[str]] = defaultdict(list)
    for path in discover_conf_files(conf_dir, selected_files):
        if path.suffix == ".json":
            data = json.loads(path.read_text(encoding="utf-8"))
            if not isinstance(data, dict):
                continue
            for task_name, entry in data.items():
                if isinstance(entry, dict) and isinstance(entry.get("container"), str):
                    images[entry["container"]].append(f"{path.name}:{task_name}")
        elif path.suffix == ".cfg":
            text, _, _ = read_text_with_newline(path)
            for lineno, line in enumerate(text.splitlines(), start=1):
                stripped = line.lstrip()
                if stripped.startswith("#"):
                    continue
                match = re.search(r'"docker"\s*:\s*"([^"]+)"', line)
                if match:
                    images[match.group(1)].append(f"{path.name}:L{lineno}")
    return dict(sorted(images.items()))


def update_exact_value(
    files: list[Path],
    old_value: str,
    new_value: str,
    dry_run: bool = False,
) -> list[ChangeRecord]:
    """Replace exact string values matching old_value across .json and .cfg files."""
    if not old_value:
        raise ValueError("old value must not be empty")
    if old_value == new_value:
        raise ValueError("old value and new value are identical")

    changes: list[ChangeRecord] = []

    for path in files:
        text, newline, ends_with_newline = read_text_with_newline(path)
        file_changes: list[ChangeRecord] = []

        if path.suffix == ".json":
            data = json.loads(text)
            if not isinstance(data, dict):
                continue
            for task_name, entry in data.items():
                if not isinstance(entry, dict):
                    continue
                for field, value in list(entry.items()):
                    if field == "__comment__":
                        continue
                    if isinstance(value, str) and value == old_value:
                        entry[field] = new_value
                        file_changes.append(
                            ChangeRecord(path, f"{task_name}.{field}", old_value, new_value)
                        )
            if file_changes and not dry_run:
                rendered = json.dumps(data, indent=4, ensure_ascii=False)
                write_text_with_newline(path, rendered, newline, ends_with_newline)

        elif path.suffix == ".cfg":
            lines = text.split("\n")
            new_lines: list[str] = []
            for idx, line in enumerate(lines, start=1):
                if line.lstrip().startswith("#"):
                    new_lines.append(line)
                    continue

                def _replace(match: re.Match[str]) -> str:
                    if match.group(1) == old_value:
                        file_changes.append(
                            ChangeRecord(path, f"L{idx}", old_value, new_value)
                        )
                        return f'"{new_value}"'
                    return match.group(0)

                new_lines.append(QUOTED_STRING_RE.sub(_replace, line))

            if file_changes and not dry_run:
                write_text_with_newline(path, "\n".join(new_lines), newline, ends_with_newline)

        changes.extend(file_changes)

    return changes


def update_image_tag(
    files: list[Path],
    image_arg: str,
    tag_arg: str | None = None,
    dry_run: bool = False,
) -> tuple[list[ChangeRecord], int]:
    """Update all occurrences of a container repository to a new tag.

    Returns (changes, total_repo_matches) so callers can distinguish
    'already up to date' from 'repository not found'.
    """
    parsed_repo, parsed_tag = split_image_ref(image_arg)
    if tag_arg is not None:
        if parsed_tag is not None:
            raise ValueError("Do not specify tag in both --image and --tag")
        repo, new_tag = parsed_repo, tag_arg
    else:
        if parsed_tag is None:
            raise ValueError("Specify image as 'repo:new_tag' or pass --tag <new_tag>")
        repo, new_tag = parsed_repo, parsed_tag

    if not repo or not new_tag:
        raise ValueError("Both image repository and tag must be non-empty")

    target_image = f"{repo}:{new_tag}"
    changes: list[ChangeRecord] = []
    matched_count = 0

    for path in files:
        text, newline, ends_with_newline = read_text_with_newline(path)
        file_changes: list[ChangeRecord] = []

        if path.suffix == ".json":
            data = json.loads(text)
            if not isinstance(data, dict):
                continue
            for task_name, entry in data.items():
                if not isinstance(entry, dict):
                    continue
                current = entry.get("container")
                if not isinstance(current, str):
                    continue
                cur_repo, _ = split_image_ref(current)
                if cur_repo == repo:
                    matched_count += 1
                    if current != target_image:
                        entry["container"] = target_image
                        file_changes.append(
                            ChangeRecord(path, f"{task_name}.container", current, target_image)
                        )
            if file_changes and not dry_run:
                rendered = json.dumps(data, indent=4, ensure_ascii=False)
                write_text_with_newline(path, rendered, newline, ends_with_newline)

        elif path.suffix == ".cfg":
            lines = text.split("\n")
            new_lines: list[str] = []
            for idx, line in enumerate(lines, start=1):
                if line.lstrip().startswith("#"):
                    new_lines.append(line)
                    continue

                def _replace(match: re.Match[str]) -> str:
                    nonlocal matched_count
                    val = match.group(1)
                    cur_repo, cur_tag = split_image_ref(val)
                    if cur_repo == repo and cur_tag is not None:
                        matched_count += 1
                        if val != target_image:
                            file_changes.append(
                                ChangeRecord(path, f"L{idx}", val, target_image)
                            )
                            return f'"{target_image}"'
                    return match.group(0)

                new_lines.append(QUOTED_STRING_RE.sub(_replace, line))

            if file_changes and not dry_run:
                write_text_with_newline(path, "\n".join(new_lines), newline, ends_with_newline)

        changes.extend(file_changes)

    return changes, matched_count


def update_task_field(
    files: list[Path],
    task_name: str,
    field: str,
    raw_value: str,
    dry_run: bool = False,
) -> tuple[list[ChangeRecord], int]:
    """Update a specific field of a named task across runtime JSON files."""
    if field == "cpu":
        try:
            new_value: Any = int(raw_value)
        except ValueError as exc:
            raise ValueError(f"cpu must be a positive integer, got: {raw_value!r}") from exc
        if new_value < 1:
            raise ValueError(f"cpu must be >= 1, got: {new_value}")
    else:
        new_value = raw_value

    json_files = [p for p in files if p.suffix == ".json"]
    changes: list[ChangeRecord] = []
    matched_count = 0

    for path in json_files:
        text, newline, ends_with_newline = read_text_with_newline(path)
        data = json.loads(text)
        if not isinstance(data, dict) or task_name not in data:
            continue
        entry = data[task_name]
        if not isinstance(entry, dict):
            continue
        matched_count += 1
        old_value = entry.get(field)
        if old_value != new_value:
            entry[field] = new_value
            changes.append(ChangeRecord(path, f"{task_name}.{field}", old_value, new_value))
            if not dry_run:
                rendered = json.dumps(data, indent=4, ensure_ascii=False)
                write_text_with_newline(path, rendered, newline, ends_with_newline)

    return changes, matched_count


def print_changes(changes: list[ChangeRecord], dry_run: bool) -> None:
    grouped: dict[Path, list[ChangeRecord]] = defaultdict(list)
    for item in changes:
        grouped[item.file].append(item)

    prefix = "[DRY-RUN] " if dry_run else ""
    for path, items in grouped.items():
        print(f"{prefix}{path.name} ({len(items)} change(s)):")
        for item in items:
            print(f"  - {item.location}: {item.old_value!r} -> {item.new_value!r}")

    action = "Would update" if dry_run else "Updated"
    print(f"\n{action} {len(changes)} occurrence(s) across {len(grouped)} file(s).")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Batch-update configuration entries (images or task fields) under conf/.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""Examples:
  python scripts/update_conf.py --list
  python scripts/update_conf.py schemabio/germline:v0.3.0 schemabio/germline:v0.3.1
  python scripts/update_conf.py --image schemabio/germline:v0.3.1
  python scripts/update_conf.py --image schemabio/germline --tag v0.3.1
  python scripts/update_conf.py --task DeepVariant --field cpu --value 16 --files runtime.32C.json
""",
    )
    parser.add_argument(
        "replace",
        nargs="*",
        metavar=("OLD", "NEW"),
        help="Exact value replacement: OLD NEW (updates matching values in conf/*.json and conf/*.cfg).",
    )
    parser.add_argument(
        "--list",
        action="store_true",
        help="List all container/docker images currently used under conf/.",
    )
    parser.add_argument(
        "--image",
        help="Upgrade an image repository to a new tag, e.g. 'schemabio/germline:v0.3.1' or 'schemabio/germline' with --tag.",
    )
    parser.add_argument(
        "--tag",
        help="New tag to use together with --image <repo>.",
    )
    parser.add_argument(
        "--task",
        help="Task name in runtime JSON files to update (requires --field and --value).",
    )
    parser.add_argument(
        "--field",
        choices=["container", "cpu", "memory", "__comment__"],
        help="Task field to update when using --task.",
    )
    parser.add_argument(
        "--value",
        help="New value to set when using --task and --field.",
    )
    parser.add_argument(
        "--conf-dir",
        type=Path,
        default=DEFAULT_CONF_DIR,
        help=f"Target conf directory (default: {DEFAULT_CONF_DIR}).",
    )
    parser.add_argument(
        "--files",
        nargs="+",
        help="Limit updates to specific files (filenames relative to --conf-dir or absolute paths).",
    )
    parser.add_argument(
        "-n",
        "--dry-run",
        action="store_true",
        help="Preview changes without modifying files.",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    modes = sum(
        [
            bool(args.list),
            bool(args.replace),
            bool(args.image),
            bool(args.task),
        ]
    )
    if modes == 0:
        parser.print_help()
        return 1
    if modes > 1:
        parser.error("Choose only one mode: --list, OLD NEW, --image, or --task.")

    try:
        if args.list:
            images = list_images(args.conf_dir, args.files)
            if not images:
                print("No container/docker images found.")
                return 0
            for image, refs in images.items():
                print(f"{image}  ({len(refs)} occurrence(s))")
                by_file: dict[str, list[str]] = defaultdict(list)
                for ref in refs:
                    fname, loc = ref.split(":", 1)
                    by_file[fname].append(loc)
                for fname, locs in by_file.items():
                    print(f"    {fname}: {', '.join(locs)}")
            return 0

        files = discover_conf_files(args.conf_dir, args.files)

        if args.replace:
            if len(args.replace) != 2:
                parser.error("Positional replacement requires exactly 2 arguments: OLD NEW")
            old_val, new_val = args.replace
            changes = update_exact_value(files, old_val, new_val, dry_run=args.dry_run)
            if not changes:
                print(f"No matching entries found for {old_val!r} in {args.conf_dir}", file=sys.stderr)
                return 1
            print_changes(changes, args.dry_run)
            return 0

        if args.image:
            changes, matched = update_image_tag(files, args.image, args.tag, dry_run=args.dry_run)
            if matched == 0:
                print(f"No matching image repository found for {args.image!r} in {args.conf_dir}", file=sys.stderr)
                return 1
            if not changes:
                print(f"All {matched} occurrence(s) are already up to date.")
                return 0
            print_changes(changes, args.dry_run)
            return 0

        if args.task:
            if not args.field or args.value is None:
                parser.error("--task requires both --field and --value")
            changes, matched = update_task_field(
                files, args.task, args.field, args.value, dry_run=args.dry_run
            )
            if matched == 0:
                print(f"Task {args.task!r} not found in any target JSON file under {args.conf_dir}", file=sys.stderr)
                return 1
            if not changes:
                print(f"Task {args.task!r}.{args.field} is already set to {args.value!r} in all {matched} file(s).")
                return 0
            print_changes(changes, args.dry_run)
            return 0

    except (FileNotFoundError, ValueError, json.JSONDecodeError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
