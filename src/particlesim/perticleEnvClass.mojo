from particleClass import Particle, Force
from Utils import lennard_jones, get_normal_vector, simple_wall_collision


@fieldwise_init
struct Env():
    var dt: Float32
    var particles: List[Particle]
    var env_border_size: Float32   

    def simple_update(mut self):
        for i in range(len(self.particles)):
            for j in range(i+1, len(self.particles)):
                var force_val = lennard_jones(self.particles[i], self.particles[j], force = True)
                var n_vect = get_normal_vector(self.particles[i], self.particles[j])
                var n_vect_rev = get_normal_vector(self.particles[j], self.particles[i])
                var force_i = Force(n_vect, force_val)
                var force_j = Force(n_vect_rev, force_val)
                self.particles[i].add_force(force_i)
                self.particles[j].add_force(force_j)
        for i in range(len(self.particles)):
            self.particles[i].apply_forces()
        for i in range(len(self.particles)):
            self.particles[i].calc_vel(self.dt)
            self.particles[i].calc_position(self.dt)
            simple_wall_collision(1000.0, self.particles[i])    


    