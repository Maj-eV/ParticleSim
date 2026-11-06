from Utils import vector_length
from elementClass import Element

@fieldwise_init
struct Force(ImplicitlyCopyable, Deinitable):
    var force: SIMD[.float32, 4]
    var force_val: Float32

    def direction(self)->SIMD[.float32, 4]: return self.force

    def amount(self)->Float32: return self.force_val

    def f_vector(self)->SIMD[.float32, 4]: return self.force*self.force_val

struct Particle(Deinitable):
    var position: SIMD[.float32, 4]
    var vel: SIMD[.float32, 4]
    var vel_val: Float32
    var acceleration : SIMD[.float32, 4]
    var accel_val: Float32
    var mass: Float32
    var particle_type: Element
    var forces: List[Force]

    def __init__(out self, position: SIMD[.float32, 4], mass: Float32, part_type: Element):
        self.position = position
        self.position[3] = 0.0
        self.mass = mass if mass > 0 else Float32.MIN
        self.vel = SIMD[.float32, 4](0.0, 0.0, 0.0, 0.0)
        self.acceleration = SIMD[.float32, 4](0.0, 0.0, 0.0, 0.0)
        self.vel_val = 0.0
        self.accel_val = 0.0
        self.particle_type = part_type
        self.forces = List[Force]()

    def v_vector(self)->SIMD[.float32,4]: return self.vel_val*self.vel

    def v_direction(self)->SIMD[.float32, 4]: return self.vel

    def a_vector(self)->SIMD[.float32, 4]: return self.accel_val*self.acceleration

    def get_position(self)->SIMD[.float32, 4]: return self.position

    def get_element_type(self)->Element: return self.particle_type

    def add_force(mut self, force: Force):
        self.forces.append(force)

    def apply_forces(mut self)-> None:
        var force_vect = self.a_vector() * self.mass # F->
        for force in self.forces:                                 #    ->
            force_vect += force.f_vector() #   E F 
        var accel_vect = force_vect / self.mass # a->
        self.accel_val = vector_length(accel_vect)
        if self.accel_val > 0:
            self.acceleration = accel_vect/self.accel_val
        else:
            self.acceleration = SIMD[.float32,4](0.0,0.0,0.0,0.0)
        self.forces.clear()
            

    def calc_vel(mut self, dt: Float32):
        var vel_vect_n = self.v_vector() + (self.a_vector() * dt)
        self.vel_val = vector_length(vel_vect_n)
        if self.vel_val >0:
            self.vel = vel_vect_n/self.vel_val
        else:
            self.vel = SIMD[.float32, 4](0.0,0.0,0.0,0.0)
    
    def calc_position(mut self, dt: Float32):
        self.position+=self.v_vector()*dt
    
    def set_vel_vector(mut self, vector: SIMD[.float32,4])-> None: self.vel = vector

    def set_pos(mut self, pos: SIMD[.float32, 4])->None:self.position = pos

