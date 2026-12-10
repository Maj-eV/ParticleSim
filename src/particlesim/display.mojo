from raylib import (
    init_window, window_should_close, close_window, set_target_fps,
    begin_drawing, end_drawing, clear_background, draw_text, draw_fps,
    draw_rectangle,
    Camera3D, CAMERA_PERSPECTIVE, Vector3,
    RAYWHITE, LIGHTGRAY,
    begin_mode_3d, draw_cube_wires, end_mode_3d, Color,
    is_mouse_button_down, MOUSE_BUTTON_LEFT, get_mouse_delta, get_mouse_x,
    rcamera, get_mouse_wheel_move, is_key_pressed, KEY_R,
)
from raylib.gui import Gui, GuiCheckBox, GuiSlider, Rectangle
from raylib.types import Matrix

from .Utils import InstancedSphere, build_instanced_sphere, make_instance_matrix


struct Displayer:
    var width: Int32
    var height: Int32
    var sidebar_width: Int32

    var camera: Camera3D
    var box_size: Float32
    var sphere_renderer: InstancedSphere
    var transforms: List[Matrix]

    # Stan lewego paska UI
    var element_names: List[String]
    var selected_idx: Int
    var ui_box_limit: Float32
    var ui_ppd: Float32
    var is_running: Bool
    var is_paused: Bool

    def __init__(
        out self,
        element_names: List[String] = List[String](),
        box_limit: Float32 = 100.0,
        ppd: Int = 10,
        width: Int32 = 1280,
        height: Int32 = 720,
        sidebar_width: Int32 = 280,
    ):
        init_window(width, height, "ParticleSim3D")
        set_target_fps(180)

        self.width = width
        self.height = height
        self.sidebar_width = sidebar_width
        self.box_size = box_limit * 2.0

        self.camera = Camera3D(
            position=Vector3(240.0, 180.0, 240.0),
            target=Vector3(0.0, 0.0, 0.0),
            up=Vector3(0.0, 1.0, 0.0),
            fovy=45.0,
            projection=CAMERA_PERSPECTIVE,
        )
        self.sphere_renderer = build_instanced_sphere(Color(255, 90, 90, 255))
        self.transforms = List[Matrix]()

        self.element_names = element_names.copy()
        self.selected_idx = 0
        self.ui_box_limit = box_limit
        self.ui_ppd = Float32(ppd)
        self.is_running = False
        self.is_paused = False

    def close(self):
        self.sphere_renderer.unload()
        close_window()

    def should_close(self) -> Bool:
        return window_should_close()

    def apply_simulation_style(mut self, box_limit: Float32, color: Color):
        self.box_size = box_limit * 2.0
        self.sphere_renderer.unload()
        self.sphere_renderer = build_instanced_sphere(color)

    def update_camera(mut self):
        if get_mouse_x() <= self.sidebar_width:
            return

        if is_mouse_button_down(MOUSE_BUTTON_LEFT):
            var mouse_delta = get_mouse_delta()
            rcamera.camera_yaw(self.camera, -mouse_delta.x * 0.003, True)
            rcamera.camera_pitch(self.camera, -mouse_delta.y * 0.003, True, True, False)

        var wheel = get_mouse_wheel_move()
        if wheel != 0.0:
            rcamera.camera_move_to_target(self.camera, -wheel * 150.0)

        if is_key_pressed(KEY_R):
            self.camera.position = Vector3(240.0, 180.0, 240.0)
            self.camera.target = Vector3(0.0, 0.0, 0.0)

    def draw_sidebar(mut self) -> Bool:
        draw_rectangle(0, 0, self.sidebar_width, self.height, Color(28, 30, 38, 255))
        draw_rectangle(self.sidebar_width, 0, 2, self.height, Color(55, 60, 75, 255))

        draw_text("KONFIGURACJA", 20, 20, 20, RAYWHITE())

        draw_text("Pierwiastek:", 20, 65, 16, LIGHTGRAY())
        var count = len(self.element_names)
        var current_name = self.element_names[self.selected_idx] if count > 0 else String("brak")

        if Gui.button(Rectangle(20, 90, 35, 30), "<") and count > 0:
            self.selected_idx = (self.selected_idx - 1 + count) % count
        draw_text(current_name, 65, 97, 18, RAYWHITE())
        if Gui.button(Rectangle(225, 90, 35, 30), ">") and count > 0:
            self.selected_idx = (self.selected_idx + 1) % count

        draw_text("Polowa boku kostki: " + String(Int(self.ui_box_limit)), 20, 145, 16, LIGHTGRAY())
        _ = GuiSlider(Rectangle(20, 170, 240, 20), "", "", self.ui_box_limit, 20.0, 300.0)

        var ppd_int = Int(self.ui_ppd)
        draw_text("PPD: " + String(ppd_int) + " (" + String(ppd_int * ppd_int * ppd_int) + " cz.)", 20, 215, 16, LIGHTGRAY())
        _ = GuiSlider(Rectangle(20, 240, 240, 20), "", "", self.ui_ppd, 2.0, 25.0)

        if self.is_running:
            _ = GuiCheckBox(Rectangle(20, 285, 20, 20), "Pauza", self.is_paused)

        var btn_label = "Restart symulacji" if self.is_running else "Start symulacji"
        var clicked_start = Gui.button(Rectangle(20, 330, 240, 40), btn_label)
        if clicked_start:
            self.is_running = True
            self.is_paused = False

        return clicked_start

    def render(
        mut self,
        posx: List[Float32],
        posy: List[Float32],
        posz: List[Float32],
        particle_count: Int,
        sigma: Float32,
    ) -> Bool:
        self.update_camera()

        begin_drawing()
        clear_background(Color(18, 18, 24, 255))

        begin_mode_3d(self.camera)

        var active_box = self.box_size if self.is_running else self.ui_box_limit * 2.0
        draw_cube_wires(
            Vector3(0.0, 0.0, 0.0),
            active_box,
            active_box,
            active_box,
            Color(100, 200, 255, 255),
        )

        if self.is_running and particle_count > 0:
            if len(self.transforms) != particle_count:
                self.transforms.clear()
                for _ in range(particle_count):
                    self.transforms.append(make_instance_matrix(1.0, 0.0, 0.0, 0.0))

            var radius = sigma * 0.5
            for i in range(particle_count):
                self.transforms[i] = make_instance_matrix(radius, posx[i], posy[i], posz[i])

            self.sphere_renderer.draw(self.transforms)

        end_mode_3d()

        var restart_requested = self.draw_sidebar()
        draw_fps(self.sidebar_width + 15, 15)

        end_drawing()

        return restart_requested
