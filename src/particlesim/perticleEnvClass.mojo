from particleClass import Particle, Force



struct Env():
    var particles: List[Particle]

    def __init__(out self, owned particles: List[Particle]):
        self.particles = particles^
