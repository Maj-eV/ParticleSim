from src.particlesim.longSIMDSimulation import SimdEnv, ParticleData
from src.particlesim.elementClass import Element
from src.particlesim.display import Displayer
from src.particlesim.gridClass import SpatialGrid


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
# Przerzuc kontruktor do klasy
    for ix in range(n_per_side):
        for iy in range(n_per_side):
            for iz in range(n_per_side):
                posx.append(start_offset + Float32(ix) * spacing)
                posy.append(start_offset + Float32(iy) * spacing)
                posz.append(start_offset + Float32(iz) * spacing)
                velx.append(0.0)
                vely.append(0.0)
                velz.append(0.0)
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


def main():
    print("SETTING UP ENV")
    var box_limit: Float32 = 400.0
    var gravity: Float32 = 10.0


    print("GENARATING PARTICLES")
    var elem = Element(name="Water", crit_press=647.1, crit_temp=220.6)
    print("PARTICLE - ", elem.get_name())
    var mass: Float32 = 9.07
    var params = ParticleData(
        sigma=elem.get_sigma(),
        epsilon=elem.get_epsilon(),
        mass=mass,
    )
    var n_per_side = 14

    print("GENERATE GRID")
    var r_cut = Float32(3.0) * elem.get_sigma()
    var grid = SpatialGrid(box_limit, r_cut, n_per_side**3)
    var dt: Float32 = 0.003125* ((params.sigma ** 2) * mass) / params.epsilon

    var env = generate_simd_env(n_per_side=n_per_side, element=elem, box_limit=box_limit)

    print("INITIALIZE DISPLAYER")
    var displayer = Displayer(box_limit=box_limit)

    print("RUNNING")
    while not displayer.should_close():
        for _ in range(4):
            grid.rebuild(env)
            env.update_verlet_position(dt)
            var lj = grid.calc_lj_forces_with_grid(env, params)
            var kinetic_and_potential = env.update_verlet_vel_and_acc(dt, gravity, box_limit, params)
            # print(lj,',',kinetic_and_potential[0],',',kinetic_and_potential[1])
        displayer.draw_LSS(env.posx, env.posy, env.posz, env.particle_count, params.sigma)
        

    displayer.close()
