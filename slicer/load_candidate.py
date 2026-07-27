"""Load a generated candidate and its anatomical guides in 3D Slicer."""

from __future__ import annotations

import json
import os
from pathlib import Path

import qt
import vtk

import slicer

CT_PATH = Path(os.environ["MS_CT"]).resolve()
HEART_PATH = Path(os.environ["MS_HEART_SEG"]).resolve()
SINUS_PATH = Path(os.environ["MS_SINUS_SEG"]).resolve()
CANDIDATE_PATH = Path(os.environ["MS_CANDIDATE"]).resolve()
METADATA_PATH = Path(os.environ["MS_METADATA"]).resolve()

HEART_NAMES = {
    "1": "myocardium",
    "2": "left_atrium",
    "3": "left_ventricle",
    "4": "right_atrium",
    "5": "right_ventricle",
    "6": "aorta",
    "7": "pulmonary_artery",
}
SINUS_NAMES = {
    "1": "LVOT",
    "2": "RCC",
    "3": "LCC",
    "4": "NCC",
}


def rename_segments(node, names):
    segmentation = node.GetSegmentation()
    for index in range(segmentation.GetNumberOfSegments()):
        segment_id = segmentation.GetNthSegmentID(index)
        segment = segmentation.GetSegment(segment_id)
        digits = "".join(char for char in segment.GetName() if char.isdigit())
        if digits in names:
            segment.SetName(names[digits])


def style_guides(node, visible_names, colors):
    display = node.GetDisplayNode()
    display.SetVisibility2DFill(True)
    display.SetVisibility2DOutline(True)
    display.SetVisibility3D(False)
    segmentation = node.GetSegmentation()
    for index in range(segmentation.GetNumberOfSegments()):
        segment_id = segmentation.GetNthSegmentID(index)
        segment = segmentation.GetSegment(segment_id)
        visible = segment.GetName() in visible_names
        segment.SetColor(*colors.get(segment.GetName(), (0.5, 0.5, 0.5)))
        display.SetSegmentVisibility(segment_id, visible)
        display.SetSegmentVisibility2DFill(segment_id, visible)
        display.SetSegmentVisibility2DOutline(segment_id, visible)
        display.SetSegmentOpacity2DFill(segment_id, 0.10)
        display.SetSegmentOpacity2DOutline(segment_id, 0.9)


def activate_editor(candidate, volume, segment_id):
    slicer.util.selectModule("SegmentEditor")
    editor = slicer.modules.segmenteditor.widgetRepresentation().self().editor
    editor.setSegmentationNode(candidate)
    editor.setSourceVolumeNode(volume)
    editor.setCurrentSegmentID(segment_id)
    editor.setActiveEffectByName("Paint")


def zoom(center):
    slicer.modules.markups.logic().JumpSlicesToLocation(*center, True)
    manager = slicer.app.layoutManager()
    for view_name in ("Red", "Yellow", "Green"):
        widget = manager.sliceWidget(view_name)
        if widget is None:
            continue
        slice_node = widget.mrmlSliceNode()
        field = slice_node.GetFieldOfView()
        aspect = field[1] / field[0] if field[0] else 1.0
        slice_node.SetFieldOfView(55.0, 55.0 * aspect, field[2])
        slice_node.UpdateMatrices()


def main():
    for path in (
        CT_PATH,
        HEART_PATH,
        SINUS_PATH,
        CANDIDATE_PATH,
        METADATA_PATH,
    ):
        if not path.exists():
            raise FileNotFoundError(path)

    metadata = json.loads(METADATA_PATH.read_text())
    center = [float(value) for value in metadata["candidate_center_ras_mm"]]
    slicer.mrmlScene.Clear(0)
    slicer.app.layoutManager().setLayout(
        slicer.vtkMRMLLayoutNode.SlicerLayoutFourUpView
    )

    volume = slicer.util.loadVolume(str(CT_PATH))
    volume.SetName("cardiac CTA")
    volume.GetDisplayNode().AutoWindowLevelOff()
    volume.GetDisplayNode().SetWindow(800)
    volume.GetDisplayNode().SetLevel(300)
    slicer.util.setSliceViewerLayers(background=volume, fit=True)

    heart = slicer.util.loadSegmentation(str(HEART_PATH))
    heart.SetName("guide | heart chambers")
    rename_segments(heart, HEART_NAMES)
    style_guides(
        heart,
        {"myocardium", "left_ventricle", "right_ventricle", "aorta"},
        {
            "myocardium": (0.85, 0.2, 0.25),
            "left_ventricle": (0.25, 0.5, 1.0),
            "right_ventricle": (0.2, 0.9, 0.4),
            "aorta": (0.95, 0.6, 0.1),
        },
    )

    sinuses = slicer.util.loadSegmentation(str(SINUS_PATH))
    sinuses.SetName("guide | aortic sinuses")
    rename_segments(sinuses, SINUS_NAMES)
    style_guides(
        sinuses,
        {"LVOT", "RCC", "NCC"},
        {
            "LVOT": (1.0, 0.75, 0.05),
            "RCC": (0.95, 0.15, 0.15),
            "NCC": (0.0, 0.75, 1.0),
        },
    )

    candidate = slicer.util.loadSegmentation(str(CANDIDATE_PATH))
    candidate.SetName("EDITABLE | membranous-septum candidate")
    segmentation = candidate.GetSegmentation()
    segment_id = segmentation.GetNthSegmentID(0)
    segment = segmentation.GetSegment(segment_id)
    segment.SetName("membranous_septum_candidate")
    segment.SetColor(1.0, 0.0, 0.9)
    display = candidate.GetDisplayNode()
    display.SetSegmentOpacity2DFill(segment_id, 1.0)
    display.SetSegmentOpacity2DOutline(segment_id, 1.0)

    locator = slicer.mrmlScene.AddNewNodeByClass(
        "vtkMRMLMarkupsFiducialNode",
        "MS candidate locator",
    )
    locator.CreateDefaultDisplayNodes()
    locator.AddControlPoint(vtk.vtkVector3d(*center), "MS")
    locator.GetDisplayNode().SetSelectedColor(1.0, 0.0, 1.0)
    locator.GetDisplayNode().SetGlyphScale(3.0)

    slicer.modules.markups.logic().JumpSlicesToLocation(*center, True)
    qt.QTimer.singleShot(
        700,
        lambda: activate_editor(candidate, volume, segment_id),
    )
    qt.QTimer.singleShot(1000, lambda: zoom(center))
    print(
        "[ms-septum] READY: continuous candidate loaded; "
        f"endpoint distance={metadata['ncc_to_myocardium_length_mm']:.2f} mm"
    )


main()
