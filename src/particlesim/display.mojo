from raylib import (
    init_window, window_should_close, close_window, set_target_fps,
    begin_drawing, end_drawing, clear_background, draw_text, draw_fps,
    Camera3D, CAMERA_PERSPECTIVE, Vector3,
    RAYWHITE, DARKGRAY, LIGHTGRAY, MAROON
)
from raylib.gui import Gui, GuiCheckBox, GuiSlider, Rectangle


def display():
    var screen_w: Int32 = 1280
    var screen_h: Int32 = 720
    var box_limit: Float32 = 1000.0
    var box_size: Float32 = box_limit * 2.0

    init_window(screen_w, screen_h, "Particle dynamic sim 3D")
    set_target_fps(60)

    var camera = Camera3D(
        position=Vector3(2400.0, 1800.0, 2400.0),
        target=Vector3(0.0, 0.0, 0.0),
        up=Vector3(0.0,0.0,0.0),
        fovy=45.0,
        projection=CAMERA_PERSPECTIVE
    )



    close_window()

