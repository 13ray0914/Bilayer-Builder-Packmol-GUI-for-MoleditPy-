"""Exercise the builder's normal Packmol launch and result handling."""

import os
import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock, patch

from PySide6.QtCore import QSettings
from PySide6.QtWidgets import QApplication, QMainWindow

from md_bilayer_builder.dialog import Builder, default_executable, resolve_executable


class PackmolTest(unittest.TestCase):
    def test_build_in_active_python_environment(self):
        app = QApplication.instance() or QApplication([])
        with tempfile.TemporaryDirectory(prefix="bilayer test ") as folder:
            prefs = QSettings(str(Path(folder) / "test.ini"), QSettings.Format.IniFormat)
            # The launcher installed with the active Python is also discoverable
            # when the GUI inherits a PATH without the Python scripts directory.
            with patch.dict(os.environ, {"PATH": ""}):
                executable = default_executable()
            self.assertTrue(executable, "Install Packmol 21.2.3 in this Python environment.")
            self.assertEqual(resolve_executable(f'"{executable}"'), Path(executable))
            main = QMainWindow()
            with patch("md_bilayer_builder.dialog.QSettings", return_value=prefs):
                builder = Builder(main)
            hub = Mock(api_version=1)
            main.moleditpy_trajectory = hub
            builder.show()
            builder.output.setText(folder)
            builder.exe.setText(executable)
            builder.auto_xy.setChecked(False)
            builder.x.setValue(28)
            builder.y.setValue(32)
            builder.water.setValue(12)
            builder.salt.setValue(0)
            builder.water_mode.setCurrentIndex(builder.water_mode.findData("total"))
            builder.total_waters.setValue(12)
            for lipid, upper, lower in builder.lipid_rows:
                upper.setValue(2 if lipid.name == "POPC" else 0)
                lower.setValue(2 if lipid.name == "DMPC" else 0)
            # Keep this test independent of the runner's graphics hardware.
            with patch.object(builder, "error") as error:
                builder.start()
                process = builder.proc
                if process:
                    finished = process.waitForFinished(45_000)
                    if not finished and builder.proc:
                        builder.stop()
                        process.waitForFinished(5_000)
                    self.assertTrue(finished, builder.log.toPlainText())
                self.assertFalse(error.called, builder.log.toPlainText())
                self.assertIsNotNone(builder.result, builder.log.toPlainText())
                hub.open.assert_called_once_with(str(builder.result))
                self.assertTrue(builder.isHidden())
                with builder.result.open(encoding="ascii") as pdb:
                    cell = next(line for line in pdb if line.startswith("CRYST1"))
                lengths = [float(cell[i:i+9]) for i in (6, 15, 24)]
                for actual, expected in zip(lengths, builder.active_plan.cell_bounds[1::2]):
                    self.assertAlmostEqual(actual, expected, delta=.006)
                builder.show()
                hub.open.return_value = False
                builder.open_result()
                self.assertTrue(builder.isVisible())
                self.assertTrue(builder.result.is_file())
                self.assertEqual(hub.open.call_count, 2)
                main.moleditpy_trajectory = None
                builder.open_result()
                self.assertIn("Large System Viewer", builder.status.text())
                self.assertTrue(builder.result.is_file())
            builder.close()
            app.processEvents()
