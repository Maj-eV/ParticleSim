from src.particlesim.longSIMDSimulation import SimdEnv, ParticleData, K
from src.particlesim.elementClass import Element
from src.particlesim.display import Displayer
from src.particlesim.gridClass import SpatialGrid
from std.collections import Optional
from std.random import randn_float64
from std.math import sqrt
from std.sys import argv
from raylib import Color
from std.python import Python, PythonObject

comptime MASS: Float32 = 9.07
comptime BOX_LIMIT: Float32 = 200.0
comptime PARTS_PER_DIM: Int = 20
comptime CRIT_TEMP: Float32 = 220.6
comptime CRIT_PRESS: Float32 = 647.1
comptime GRAVITY: Float32 = 10.0
comptime ELEM_NAME = "Water"


def generate_simd_env(
    n_per_side: Int,
    element: Element,
    box_limit: Float32,
) -> SimdEnv:
    var posx = List[Float32]()
    var posy = List[Float32]()
    var posz = List[Float32]()
    var velx = List[Float32]()
    var vely = List[Float32]()
    var velz = List[Float32]()
    var accx = List[Float32]()
    var accy = List[Float32]()
    var accz = List[Float32]()

    var spacing = element.get_sigma() * Float32(2.0)
    var total_width = Float32(n_per_side - 1) * spacing
    var start_offset = -total_width * Float32(0.5)

    if total_width * Float32(0.5) >= box_limit - element.get_sigma():
        print("UWAGA: Kostka cząstek jest większa niż box_limit! Zmniejsz n_per_side lub powiększ box.")

    for ix in range(n_per_side):
        for iy in range(n_per_side):
            for iz in range(n_per_side):
                posx.append(start_offset + Float32(ix) * spacing)
                posy.append(start_offset + Float32(iy) * spacing)
                posz.append(start_offset + Float32(iz) * spacing)
                velx.append(Float32(10.0 * randn_float64()))
                vely.append(Float32(10.0 * randn_float64()))
                velz.append(Float32(10.0 * randn_float64()))
                accx.append(0.0)
                accy.append(0.0)
                accz.append(0.0)

    var count = n_per_side * n_per_side * n_per_side
    var env = SimdEnv(
        posx=posx^,
        posy=posy^,
        posz=posz^,
        velx=velx^,
        vely=vely^,
        velz=velz^,
        accx=accx^,
        accy=accy^,
        accz=accz^,
        particle_count=count,
    )
    env.pad_data()
    return env^


def generate_particle(name: String, cp: Float32, ct: Float32, mass: Float32) -> Tuple[ParticleData, Element]:
    print("GENERATING PARTICLE")
    var elem = Element(name=name, crit_press=cp, crit_temp=ct)
    print("PARTICLE - ", elem.get_name())
    var params = ParticleData(
        sigma=elem.get_sigma(),
        epsilon=elem.get_epsilon(),
        mass=mass,
    )
    return params, elem


def generate_grid(element: Element, box_limit: Float32, ppd: Int) -> SpatialGrid:
    print("GENERATE GRID")
    var r_cut = Float32(3.0) * element.get_sigma()
    var grid = SpatialGrid(box_limit, r_cut, ppd ** 3)
    return grid^


def generate_environment(element: Element, particles_per_dim: Int, box_limit: Float32) -> SimdEnv:
    print("GENERATING ENVIRONMENT")
    var env = generate_simd_env(n_per_side=particles_per_dim, element=element, box_limit=box_limit)
    return env^


def init_displayer(box_size: Float32) -> Displayer:
    print("INITIALIZE DISPLAYER")
    var displayer = Displayer(box_limit=box_size)
    displayer.is_running = True
    return displayer^


def hex_char_to_int(b: UInt8) -> Int:
    if b >= UInt8(ord("0")) and b <= UInt8(ord("9")):
        return Int(b - UInt8(ord("0")))
    if b >= UInt8(ord("a")) and b <= UInt8(ord("f")):
        return Int(b - UInt8(ord("a"))) + 10
    if b >= UInt8(ord("A")) and b <= UInt8(ord("F")):
        return Int(b - UInt8(ord("A"))) + 10
    return 0


def parse_hex_color(hex_str: String) -> Color:
    var bytes = hex_str.as_bytes()
    if len(bytes) != 7 or bytes[0] != UInt8(ord("#")):
        return Color(255, 90, 90, 255)
    var r = UInt8(hex_char_to_int(bytes[1]) * 16 + hex_char_to_int(bytes[2]))
    var g = UInt8(hex_char_to_int(bytes[3]) * 16 + hex_char_to_int(bytes[4]))
    var b = UInt8(hex_char_to_int(bytes[5]) * 16 + hex_char_to_int(bytes[6]))
    return Color(r, g, b, 255)


def step_physics(
    mut environment: SimdEnv,
    mut grid: SpatialGrid,
    imm params: ParticleData,
    imm gravity: Float32,
    imm box_limit: Float32,
    imm dt: Float32,
):
    for _ in range(8):
        environment.update_verlet_position(dt)
        grid.rebuild(environment)
        var lj = grid.calc_lj_forces_with_grid(environment, params)
        var kinetic, potential = environment.update_verlet_vel_and_acc(dt, gravity, box_limit, params)
        print(kinetic + potential + lj)



def run_sim(
    mut displayer: Displayer,
    mut environment: SimdEnv,
    mut grid: SpatialGrid,
    imm params: ParticleData,
    imm gravity: Float32,
    imm box_limit: Float32,
    imm dt: Float32,
):
    print("RUNNING")
    while not displayer.should_close():
        if not displayer.is_paused:
            step_physics(environment, grid, params, gravity, box_limit, dt)
        _ = displayer.render(
            environment.posx,
            environment.posy,
            environment.posz,
            environment.particle_count,
            params.sigma,
        )
    displayer.close()


def run_sim_headless(
    mut environment: SimdEnv,
    mut grid: SpatialGrid,
    imm params: ParticleData,
    imm gravity: Float32,
    imm box_limit: Float32,
    imm dt: Float32,
    imm should_save: Bool,
    imm save_path: String,
    steps: Int = 500,
):
    print("RUNNING HEADLESS")
    for _ in range(steps):
        step_physics(environment, grid, params, gravity, box_limit, dt)
    if should_save:
        print("Zapisywanie wyników do:", save_path)


def run_gui_loop(mut displayer: Displayer, rows: PythonObject) raises:
    var env: Optional[SimdEnv] = None
    var grid: Optional[SpatialGrid] = None
    var params = ParticleData(sigma=3.0, epsilon=1.0, mass=1.0)
    var active_box_limit = displayer.ui_box_limit
    var dt: Float32 = 0.0
    var empty_list = List[Float32]()

    while not displayer.should_close():
        if displayer.is_running and not displayer.is_paused and env and grid:
            step_physics(env.value(), grid.value(), params, GRAVITY, active_box_limit, dt)

        var restart: Bool
        if env:
            restart = displayer.render(
                env.value().posx,
                env.value().posy,
                env.value().posz,
                env.value().particle_count,
                params.sigma,
            )
        else:
            restart = displayer.render(empty_list, empty_list, empty_list, 0, params.sigma)

        if restart and len(displayer.element_names) > 0:
            var selected_row = rows[displayer.selected_idx]
            var name = String(selected_row[0])
            var mass = Float32(py=selected_row[1])
            var crit_t = Float32(py=selected_row[2])
            var crit_p = Float32(py=selected_row[3])
            var color = parse_hex_color(String(selected_row[4])) if len(selected_row) >= 5 else Color(255, 90, 90, 255)

            active_box_limit = displayer.ui_box_limit
            var ppd = Int(displayer.ui_ppd)

            displayer.apply_simulation_style(active_box_limit, color)

            var new_params, elem = generate_particle(name, crit_p, crit_t, mass)
            params = new_params
            dt = 0.003125 * params.sigma * sqrt(mass / params.epsilon)
            env = generate_environment(elem, ppd, active_box_limit)
            grid = generate_grid(elem, active_box_limit, ppd)

    displayer.close()


def main() raises:
    var args = argv()

    var sys_py = Python.import_module("sys")
    sys_py.path.append("python/src")
    var db = Python.import_module("database")
    db.init_table("particle.db")
    var rows = db.get_particles("particle.db")
    if len(rows) == 0:
        db.add_particle("particle.db", ELEM_NAME, MASS, CRIT_TEMP, CRIT_PRESS)
        rows = db.get_particles("particle.db")

    if len(args) == 6:
        var ppd: Int
        var bs: Float32
        var element: String
        var save_path: String
        var display: Bool

        try:
            ppd = atol(String(args[1]))
            bs = Float32(atof(String(args[2])))
            element = String(args[3])
            save_path = String(args[4])
            display = String(args[5]) == "True"
        except e:
            print("[ERROR] Błędne argumenty CLI:", e)
            return

        var should_save = save_path != "None"

        var mass = MASS
        var crit_t = CRIT_TEMP
        var crit_p = CRIT_PRESS

        for row in rows:
            if String(row[0]).lower() == element.lower():
                mass = Float32(py=row[1])
                crit_t = Float32(py=row[2])
                crit_p = Float32(py=row[3])
                break

        var params, elem = generate_particle(element, crit_p, crit_t, mass)
        var dt: Float32 = 0.003125 * params.sigma * sqrt(mass / params.epsilon)
        var env = generate_environment(elem, ppd, bs)
        var grid = generate_grid(elem, bs, ppd)

        if display:
            var displayer = init_displayer(bs)
            run_sim(displayer, env, grid, params, GRAVITY, bs, dt)
        else:
            run_sim_headless(env, grid, params, GRAVITY, bs, dt, should_save, save_path)

    elif len(args) == 1:
        var element_names = List[String]()
        for row in rows:
            element_names.append(String(row[0]))

        var displayer = Displayer(element_names=element_names)
        run_gui_loop(displayer, rows)

    else:
        print("Użycie: main.mojo <ppd> <bs> <element> <save_path> <display>  lub bez argumentów dla GUI")
