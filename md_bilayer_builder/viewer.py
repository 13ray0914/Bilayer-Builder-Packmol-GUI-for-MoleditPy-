"""Pre-build packing constraints. Packed PDBs open in Large System Viewer."""
import pyvista as pv
from pyvistaqt import QtInteractor
from PySide6.QtCore import Qt
from PySide6.QtWidgets import QDialog, QHBoxLayout, QLabel, QPushButton, QVBoxLayout


class ConstraintPreview(QDialog):
    def __init__(self, parent, plan):
        super().__init__(parent)
        self.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        self.setWindowTitle("Packing Constraints in 3D")
        self.resize(870, 640)
        root = QVBoxLayout(self)
        self.plot = QtInteractor(self)
        root.addWidget(self.plot.interactor, 1)
        self.plot.set_background("#182731")
        controls = QHBoxLayout()
        root.addLayout(controls)
        bounds = plan.cell_bounds
        x0, x1, y0, y1, low, high = bounds
        midplane = plan.membrane_origin[2]
        for start, end in [(midplane + plan.interfaces[0], high), (low, midplane - plan.interfaces[1])]:
            if end > start:
                self.plot.add_mesh(pv.Box(bounds=(x0,x1,y0,y1,start,end)), color="#62b8ed", opacity=0.22)
        for (_, u, l), h in zip(plan.rows, plan.heads):
            for count, z in [(u, h), (l, -h)]:
                if count:
                    self.plane(plan, z, "#f5b968")
        for z in (plan.settings.tail_band, -plan.settings.tail_band):
            self.plane(plan, z, "#79c9a8")
        legend = "Blue — water layers     Orange — head boundaries     Green — tail boundaries"
        for placement in plan.placements:
            self.plot.add_points(placement.xyz + plan.membrane_origin,color="#f488cc",point_size=7,render_points_as_spheres=True)
        if plan.placements:
            legend += "     Pink — embedded molecules"
        controls.addWidget(QLabel(legend))
        self.plot.add_mesh(pv.Box(bounds=bounds), style="wireframe", color="#b5c6cf", line_width=1)
        self.plot.add_axes()
        self.plot.camera_position = [(1.5,-2.4,.95), (0,0,0), (0,0,1)]
        self.plot.reset_camera()
        tools = QHBoxLayout()
        root.addLayout(tools)
        tools.addWidget(QLabel("Drag with the left mouse button to rotate. Scroll to zoom."))
        tools.addStretch()
        for text, slot in [("Side View", self.plot.view_xz), ("Top View", self.plot.view_xy)]:
            btn = QPushButton(text)
            btn.clicked.connect(lambda _, callback=slot: callback())
            tools.addWidget(btn)

    def plane(self, plan, z, color):
        x, y, midplane = plan.membrane_origin
        mesh = pv.Plane(center=(x,y,midplane + z), direction=(0,0,1), i_size=plan.x, j_size=plan.y,
                        i_resolution=1, j_resolution=1)
        self.plot.add_mesh(mesh, color=color, opacity=.34, show_edges=True, edge_color=color)

    def closeEvent(self, event):
        self.plot.close()
        super().closeEvent(event)
