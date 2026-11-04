from Utils import normalize_force

@fieldwise_init
struct Force(ImplicitlyCopyable, Deinitable):
    var force: SIMD[.float32, 4]

    def details(self)->SIMD[.float32, 4]: return self.force

struct Particle(Deinitable):
    var position: SIMD[.float32, 4]
    var vel: SIMD[.float32, 4]
    var acceleration : SIMD[.float32, 4]
    var mass: Float32

    def __init__(out self, position: SIMD[.float32, 4], mass: Float32):
        self.position = position
        self.position[3] = 0.0
        self.mass = mass if mass > 0 else Float32.MIN
        self.vel = SIMD[.float32, 4](0.0, 0.0, 0.0, 0.0)
        self.acceleration = SIMD[.float32, 4](0.0, 0.0, 0.0, 0.0)

    
    def apply_forces(mut self, forces: List[Force])-> None:
        ref summed_forces = self.acceleration
        for force in forces:
            summed_forces += force.details()
        normalize_force(summed_forces)
    


