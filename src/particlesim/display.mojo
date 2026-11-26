from raylib import (
    init_window, window_should_close, close_window, set_target_fps,
    begin_drawing, end_drawing, clear_background, draw_text, draw_fps,
    Camera3D, CAMERA_PERSPECTIVE, Vector3,
    RAYWHITE, DARKGRAY, LIGHTGRAY, MAROON,
    CAMERA_ORBITAL, begin_mode_3d, draw_cube_wires, end_mode_3d, draw_sphere, Color, is_mouse_button_down, MOUSE_BUTTON_LEFT, get_mouse_delta, rcamera, get_mouse_wheel_move, is_key_pressed, KEY_R
)
from raylib.gui import Gui, GuiCheckBox, GuiSlider, Rectangle
from .particleClass import Particle
from raylib.types import Matrix

from .Utils import InstancedSphere, build_instanced_sphere, make_instance_matrix

from std.time import perf_counter_ns

struct Displayer():
    var camera: Camera3D
    var box_size: Float32
    var sphere_renderer: InstancedSphere
    var transforms: List[Matrix]

    def __init__(out self, box_limit: Float32 = 100.0, width: Int32 = 1280, height: Int32 = 720, radius: Float32 = 1.0):
        init_window(width, height, "ParticleSim3D")
        set_target_fps(180)
        self.box_size = box_limit * 2.0
        self.camera = Camera3D(
            position=Vector3(240.0,180.0,240.0),
            target=Vector3(0.0,0.0,0.0),
            up=Vector3(0.0,1.0,0.0),
            fovy=45.0,
            projection=CAMERA_PERSPECTIVE
        )
        self.sphere_renderer = build_instanced_sphere(Color(255,90,90,255))
        self.transforms = List[Matrix]()
    

    def close(self):
        self.sphere_renderer.unload()
        close_window()
    
    
    def should_close(self) -> Bool:
        return window_should_close()
    
    def update_camera(mut self):
        if is_mouse_button_down(MOUSE_BUTTON_LEFT):
            var mouse_delta = get_mouse_delta()
            rcamera.camera_yaw(self.camera, -mouse_delta.x * 0.003, True)
            rcamera.camera_pitch(self.camera, -mouse_delta.y * 0.003, True, True, False)
        
        var wheel = get_mouse_wheel_move()
        if wheel != 0.0:
            rcamera.camera_move_to_target(self.camera, -wheel * 150.0)

        if is_key_pressed(KEY_R):
            self.camera.position = Vector3(2400.0, 1800.0, 2400.0)
            self.camera.target = Vector3(0.0, 0.0, 0.0)

    def draw_OOP(mut self, particles: List[Particle]) -> None:

        # self.update_camera()

        # begin_drawing()
        # clear_background(Color(18,18,24,255))

        # begin_mode_3d(self.camera)
        
        # draw_cube_wires(Vector3(0.0,0.0,0.0), self.box_size, self.box_size, self.box_size, Color(100,200,255,255))

        # for i in range(len(particles)):
        #     var coords = particles[i].get_position()
        #     var radius = particles[i].get_sigma() * 0.5
        #     draw_sphere(Vector3(coords[0], coords[1], coords[2]), radius, Color(255, 90, 90, 255))
        
        # end_mode_3d()
        # draw_fps(15,15)
        # end_drawing()
        self.update_camera()

        # Dopasuj rozmiar bufora macierzy tylko raz (lub gdy zmieni się liczba cząstek)
        var n = len(particles)
        if len(self.transforms) != n:
            self.transforms.clear()
            for _ in range(n):
                self.transforms.append(make_instance_matrix(1.0, 0.0, 0.0, 0.0))

        # Zaktualizuj pozycje i promienie cząstek
        for i in range(n):
            var coords = particles[i].get_position()
            var radius = particles[i].get_sigma() * 0.5
            self.transforms[i] = make_instance_matrix(
                radius, coords[0], coords[1], coords[2]
            )

        begin_drawing()
        clear_background(Color(18, 18, 24, 255))

        begin_mode_3d(self.camera)

        draw_cube_wires(
            Vector3(0.0, 0.0, 0.0),
            self.box_size,
            self.box_size,
            self.box_size,
            Color(100, 200, 255, 255),
        )

        # Zamiast pętli z draw_sphere -> 1 wywołanie dla wszystkich cząstek naraz:
        self.sphere_renderer.draw(self.transforms)

        end_mode_3d()
        draw_fps(15, 15)
        end_drawing()
    

    def draw_LSS(mut self, posx:List[Float32], posy:List[Float32], posz:List[Float32], particle_count:Int, sigma:Float32):
        self.update_camera()
        
        if len(self.transforms) != particle_count:
            self.transforms.clear()
            for _ in range(particle_count):
                self.transforms.append(make_instance_matrix(1.0, 0.0, 0.0, 0.0))

        var radius = sigma * 0.5
        for i in range(particle_count):
            self.transforms[i] = make_instance_matrix(radius,posx[i], posy[i], posz[i])
        
        begin_drawing()
        clear_background(Color(18, 18, 24, 255))

        begin_mode_3d(self.camera)

        draw_cube_wires(
            Vector3(0.0, 0.0, 0.0),
            self.box_size,
            self.box_size,
            self.box_size,
            Color(100, 200, 255, 255),
        )

        self.sphere_renderer.draw(self.transforms)

        end_mode_3d()
        draw_fps(15, 15)
        end_drawing()
        


