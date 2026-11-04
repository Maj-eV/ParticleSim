import std.math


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

    def __init__(out self, position: SIMD[.float32, 4], mass: Float32):
        self.position = position
        self.position[3] = 0.0
        self.mass = mass if mass > 0 else Float32.MIN
        self.vel = SIMD[.float32, 4](0.0, 0.0, 0.0, 0.0)
        self.acceleration = SIMD[.float32, 4](0.0, 0.0, 0.0, 0.0)
        self.vel_val = 0.0
        self.accel_val = 0.0

    def v_vector(self)->SIMD[.float32,4]: return self.vel_val*self.vel

    def a_vector(self)->SIMD[.float32, 4]: return self.accel_val*self.acceleration

    
    def apply_forces(mut self, forces: List[Force])-> None:
        var force_vect = self.a_vector() * self.mass # F->
        for force in forces:                                 #    ->
            force_vect += force.f_vector() #   E F 
        var accel_vect = force_vect / self.mass # a->
        var accel_length = (accel_vect * accel_vect).reduce_add()
        self.accel_val = std.math.sqrt(accel_length)
        if self.accel_val > 0:
            self.acceleration = accel_vect/self.accel_val
        else:
            self.acceleration = SIMD[.float32,4](0.0,0.0,0.0,0.0)
            

    def calc_vel(mut self, dt: Float32):
        var vel_vect_n = self.v_vector() + (self.a_vector() * dt)
        var vel_length = (vel_vect_n * vel_vect_n).reduce_add()
        self.vel_val = std.math.sqrt(vel_length)
        if self.vel_val >0:
            self.vel = vel_vect_n/self.vel_val
        else:
            self.vel = SIMD[.float32, 4](0.0,0.0,0.0,0.0)
    
    def calc_position(mut self, dt: Float32):
        self.position+=self.v_vector()*dt

