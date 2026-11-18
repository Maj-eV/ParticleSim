from src.particlesim.particleEnvClass import Env
from src.particlesim.elementClass import Element
from src.particlesim.display import Displayer
from src.particlesim.particleClass import Particle
import std.math
import std.random

def generate_particles(
    n_per_side: Int,
    element: Element,
    mass: Float32,
    box_limit: Float32
) -> List[Particle]:
    var particles = List[Particle]()
    
    var spacing = element.get_sigma() * Float32(1.15)
    var total_width = Float32(n_per_side - 1) * spacing
    var start_offset = -total_width * Float32(0.5)

    if total_width * Float32(0.5) >= box_limit - element.get_sigma():
        print("UWAGA: Kostka cząstek jest większa niż box_limit! Zmniejsz n_per_side lub powiększ box.")

    for ix in range(n_per_side):
        for iy in range(n_per_side):
            for iz in range(n_per_side):
                var px = start_offset + Float32(ix) * spacing
                var py = start_offset + Float32(iy) * spacing
                var pz = start_offset + Float32(iz) * spacing
                var pos = SIMD[DType.float32, 4](px, py, pz, 0.0)

            
                particles.append(Particle(position=pos, mass=mass, part_type=element))

    return particles^

def main():
    print("SETTING UP ENV")
    var box_limit: Float32 = 100.0
    var dt: Float32 = 0.008

    print("GENARATING PARTICLES")
    var elem = Element(name="Water", crit_press=647.1, crit_temp=220.6)
    print("PARTICLE - ", elem.get_name())

    var particles = generate_particles(n_per_side=10, box_limit=box_limit, element=elem, mass=18.015)

    print("INITIALIZE ENVIRONMENT AND DISPLAYER")
    var displayer = Displayer(box_limit = box_limit)
    var env = Env(
        dt = dt,
        particles = particles^,
        env_border_size=box_limit,
        displayer = displayer^
    )

    print("RUNNING")
    env.run()


    

