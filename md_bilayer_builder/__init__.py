PLUGIN_NAME = "Bilayer Builder (Packmol-GUI for MoleditPy)"
PLUGIN_VERSION = "1.0.3"
PLUGIN_AUTHOR = "13ray0914"
PLUGIN_LICENSE = "MIT"
PLUGIN_DESCRIPTION = "Build lipid bilayers with Packmol, embed proteins and small molecules, and display results in MoleditPy with Large System Viewer (0.6.0 or later)."
PLUGIN_SUPPORTED_MOLEDITPY_VERSION = ">=5.0.0, <6.0.0"
PLUGIN_SUPPORTED_PYTHON_VERSION = ">=3.9, <3.15"
PLUGIN_SUPPORTED_OS = ["Windows", "macOS", "Linux", "WSL"]
PLUGIN_TAGS = ["Generator", "MD"]
PLUGIN_DEPENDENCIES = ["PySide6-Essentials", "numpy", "pyvista", "pyvistaqt"]
PLUGIN_OPTIONAL_DEPENDENCIES = ["rdkit"]


def initialize(context):
    def open_builder():
        dialog = context.get_window("builder")
        if dialog is None:
            from .dialog import Builder
            dialog = Builder(context.get_main_window())
            context.register_window("builder", dialog)
        dialog.show()
        dialog.raise_()
        dialog.activateWindow()

    context.add_menu_action(f"Plugin/{PLUGIN_NAME}", open_builder)
