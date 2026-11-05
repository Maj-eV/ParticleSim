from particleClass import Particle, Force


@fieldwise_init
struct Env():
    var particles: List[Particle]    

    def lennard_lones(self):
        ...

    def get_distance(self):
            
