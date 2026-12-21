"""Unit tests for scripts/update_conf.py."""

from __future__ import annotations

import json
from pathlib import Path
import shutil
import tempfile
import unittest

from scripts import update_conf


REPO_CONF = Path(__file__).resolve().parent.parent / "conf"


class UpdateConfTest(unittest.TestCase):
    def setUp(self) -> None:
        self.tmpdir = tempfile.TemporaryDirectory()
        self.conf_dir = Path(self.tmpdir.name) / "conf"
        shutil.copytree(REPO_CONF, self.conf_dir)

    def tearDown(self) -> None:
        self.tmpdir.cleanup()

    def test_exact_replace_updates_json_and_cfg_without_touching_comments(self) -> None:
        current_germline = json.loads(
            (self.conf_dir / "runtime.32C.json").read_text(encoding="utf-8")
        )["Germline"]["container"]
        current_bwa = json.loads(
            (self.conf_dir / "runtime.32C.json").read_text(encoding="utf-8")
        )["BwaAlign"]["container"]
        rc = update_conf.main(
            [
                current_germline,
                "schemabio/germline:v0.3.1",
                "--conf-dir",
                str(self.conf_dir),
            ]
        )
        self.assertEqual(rc, 0)

        for cfg_name in ("local.cfg", "lsf.cfg", "slurm.cfg"):
            text = (self.conf_dir / cfg_name).read_text(encoding="utf-8")
            self.assertIn('"docker": "schemabio/germline:v0.3.1"', text)
            self.assertNotIn(current_germline, text)

        for json_name in ("runtime.32C.json", "runtime.16C.json", "runtime.local.json"):
            data = json.loads((self.conf_dir / json_name).read_text(encoding="utf-8"))
            self.assertEqual(data["Germline"]["container"], "schemabio/germline:v0.3.1")
            self.assertEqual(data["SNPInDelReport"]["container"], "schemabio/germline:v0.3.1")
            self.assertEqual(data["BwaAlign"]["container"], current_bwa)

    def test_dry_run_does_not_modify_files(self) -> None:
        before = (self.conf_dir / "runtime.32C.json").read_bytes()
        current_germline = json.loads(before.decode("utf-8"))["Germline"]["container"]
        rc = update_conf.main(
            [
                current_germline,
                "schemabio/germline:v0.3.1",
                "--conf-dir",
                str(self.conf_dir),
                "--dry-run",
            ]
        )
        self.assertEqual(rc, 0)
        self.assertEqual((self.conf_dir / "runtime.32C.json").read_bytes(), before)

    def test_image_mode_updates_repo_regardless_of_current_tag(self) -> None:
        rc = update_conf.main(
            [
                "--image",
                "schemabio/mapping:v1.3.0",
                "--conf-dir",
                str(self.conf_dir),
            ]
        )
        self.assertEqual(rc, 0)
        for json_name in ("runtime.32C.json", "runtime.16C.json", "runtime.local.json"):
            data = json.loads((self.conf_dir / json_name).read_text(encoding="utf-8"))
            self.assertEqual(data["Fastp"]["container"], "schemabio/mapping:v1.3.0")
            self.assertEqual(data["BwaAlign"]["container"], "schemabio/mapping:v1.3.0")
            self.assertEqual(data["Xamdst"]["container"], "schemabio/mapping:v1.3.0")

        # Running again with same tag should succeed as already up to date.
        rc_again = update_conf.main(
            [
                "--image",
                "schemabio/mapping",
                "--tag",
                "v1.3.0",
                "--conf-dir",
                str(self.conf_dir),
            ]
        )
        self.assertEqual(rc_again, 0)

    def test_task_field_update_scoped_to_selected_file(self) -> None:
        rc = update_conf.main(
            [
                "--task",
                "DeepVariant",
                "--field",
                "cpu",
                "--value",
                "16",
                "--files",
                "runtime.32C.json",
                "--conf-dir",
                str(self.conf_dir),
            ]
        )
        self.assertEqual(rc, 0)
        data_32 = json.loads((self.conf_dir / "runtime.32C.json").read_text(encoding="utf-8"))
        data_16 = json.loads((self.conf_dir / "runtime.16C.json").read_text(encoding="utf-8"))
        self.assertEqual(data_32["DeepVariant"]["cpu"], 16)
        self.assertEqual(data_16["DeepVariant"]["cpu"], 12)

    def test_missing_value_returns_nonzero(self) -> None:
        rc = update_conf.main(
            [
                "schemabio/nonexistent:v9.9.9",
                "schemabio/nonexistent:v9.9.10",
                "--conf-dir",
                str(self.conf_dir),
            ]
        )
        self.assertEqual(rc, 1)

    def test_list_mode_finds_all_images(self) -> None:
        images = update_conf.list_images(self.conf_dir)
        current_germline = json.loads(
            (self.conf_dir / "runtime.32C.json").read_text(encoding="utf-8")
        )["Germline"]["container"]
        self.assertIn(current_germline, images)
        # 3 cfg files + 9 entries * 3 runtime json files = 30 occurrences
        self.assertEqual(len(images[current_germline]), 30)


if __name__ == "__main__":
    unittest.main()
