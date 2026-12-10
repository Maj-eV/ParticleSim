from src.particlesim.longSIMDSimulation import SimdEnv, ParticleData, K
from src.particlesim.elementClass import Element
from src.particlesim.display import Displayer
from src.particlesim.gridClass import SpatialGrid
from std.random import randn_float64
from std.math import sqrt
from std.sys import argv

comptime MASS: Float32 = 9.07
comptime BOX_LIMIT: Float32 = 200
comptime PARTS_PER_DIM = 20
comptime CRIT_TEMP = 220.6
comptime CRIT_PRESS = 647.1
comptime GRAVITY = 10.0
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
# Przerzuc konstruktor do klasy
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

def generate_particle(name:String, cp: Float32, ct: Float32, mass: Float32) -> Tuple[ParticleData, Element]:
    print("GENARATING PARTICLE")
    var elem = Element(name=name, crit_press=cp, crit_temp=ct)
    print("PARTICLE - ", elem.get_name())
    var params = ParticleData(
        sigma=elem.get_sigma(),
        epsilon=elem.get_epsilon(),
        mass=mass,
    )
    return params, elem

def generate_grid(element:Element, params:ParticleData) -> SpatialGrid:
    print("GENERATE GRID")
    var r_cut = Float32(3.0) * element.get_sigma()
    var grid = SpatialGrid(BOX_LIMIT, r_cut, PARTS_PER_DIM**3)
    return grid^

def generate_environment(element: Element, particles_per_dim:Int, box_limit:Float32) -> SimdEnv:
    print("GENERATING ENVIRONMENT")
    var env = generate_simd_env(n_per_side=particles_per_dim, element=element, box_limit=box_limit)
    return env^

def init_displayer(box_size: Float32) -> Displayer:
    print("INITIALIZE DISPLAYER")
    var displayer = Displayer(box_limit=box_size)
    return displayer^



def run_sim(mut displayer:Displayer, mut environment:SimdEnv, mut grid:SpatialGrid, imm params: ParticleData, imm gravity: Float32, imm box_limit: Float32, imm dt:Float32):
    print("RUNNING")
    while not displayer.should_close():
        for _ in range(8):
            environment.update_verlet_position(dt)
            grid.rebuild(environment)
            var lj = grid.calc_lj_forces_with_grid(environment, params)
            var kinetic, potential = environment.update_verlet_vel_and_acc(dt, gravity, box_limit, params)
            print(kinetic+potential+lj)
        displayer.draw_LSS(environment.posx, environment.posy, environment.posz, environment.particle_count, params.sigma)
    displayer.close()


def main():
    var args = argv()
    try:
        var ppd: Int = atol(String(args[1]))
        var bs: Int = atol(String(args[2]))
        var element: String = args[3]
        var save_path: String = args[4]
        var display: Bool = String(args[5]) == "True"
        var should_save = save_path != "None"
    except e:
        print("[ERROR] ", e)


    var params, elem = generate_particle(ELEM_NAME, CRIT_PRESS, CRIT_TEMP, MASS)
    var dt: Float32 = 0.003125* ((params.sigma ** 2) * MASS) / params.epsilon
    var env = generate_environment(elem, PARTS_PER_DIM, BOX_LIMIT)
    var grid = generate_grid(elem, params)
    var displayer = init_displayer(BOX_LIMIT)
    run_sim(displayer, env, grid, params, GRAVITY, BOX_LIMIT, dt)
    