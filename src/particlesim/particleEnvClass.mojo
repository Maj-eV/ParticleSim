from .particleClass import Particle, Force
from .Utils import lennard_jones, lennard_jones_pair, get_normal_vector, simple_wall_collision, lj_wall_collision, spring_wall_collision
from .display import Displayer
from std.math import isnan
from std.time import perf_counter_ns

@fieldwise_init
struct Env():
    var dt: Float32
    var particles: List[Particle]
    var env_border_size: Float32
    var displayer: Displayer

    def simple_update(mut self):
        var gravity: Float32 = 4.0
        var down_dir = SIMD[DType.float32, 4](0.0, -1.0, 0.0, 0.0)
        for i in range(len(self.particles)):
            for j in range(i+1, len(self.particles)):
                var force_val = lennard_jones(self.particles[i], self.particles[j])[1]
                var n_vect = get_normal_vector(self.particles[i], self.particles[j])
                var n_vect_rev = -n_vect
                var force_i = Force(n_vect, force_val)
                var force_j = Force(n_vect_rev, force_val)
                self.particles[i].add_force(force_i)
                self.particles[j].add_force(force_j)
        for i in range(len(self.particles)):
            var f_grav = Force(
                force = down_dir,
                force_val = self.particles[i].get_mass() * gravity
            )
            self.particles[i].forces.append(f_grav)
            self.particles[i].apply_forces()
            self.particles[i].calc_vel(self.dt)
            self.particles[i].calc_position(self.dt)
            simple_wall_collision(self.env_border_size, self.particles[i])
            var pos = self.particles[i].get_position()
            if isnan(pos[0]) or isnan(pos[1]) or isnan(pos[2]):
                print("ERROR: WYKRYTO NaN DLA CZĄSTKI NR:", i)
    
    def verlet_update(mut self) -> Float32:
        var gravity: Float32 = 4.0
        var down_dir = SIMD[DType.float32, 4](0.0, -1.0, 0.0, 0.0)
        var total_lj_energy: Float32 = 0.0
        var total_kinetic_energy: Float32 = 0.0
        var total_potential_energy: Float32 = 0.0
        for i in range(len(self.particles)):
            self.particles[i].calc_verlet_position(self.dt)
        for i in range(len(self.particles)):
            for j in range(i+1, len(self.particles)):
                var energy_force = lennard_jones_pair(self.particles[i], self.particles[j])
                total_lj_energy += energy_force[0]
                self.particles[i].force += energy_force[1]
                self.particles[j].force -= energy_force[1]
        for i in range(len(self.particles)):
            var m = self.particles[i].get_mass()
            var f_grav = Force(
                force = down_dir,
                force_val = m * gravity
            )
            self.particles[i].sum_f(f_grav)
            # total_potential_energy += lj_wall_collision(self.env_border_size, self.particles[i])
            total_potential_energy += spring_wall_collision(self.env_border_size, self.particles[i])
            self.particles[i].calc_verlet_vectors(self.dt)
            self.particles[i].clean_f()
            # simple_wall_collision(self.env_border_size, self.particles[i])
            var pos = self.particles[i].get_position()
            if isnan(pos[0]) or isnan(pos[1]) or isnan(pos[2]):
                print("ERROR: WYKRYTO NaN DLA CZĄSTKI NR:", i)
            var v = self.particles[i].vel_val
            total_kinetic_energy += Float32(0.5) * m * v * v
            total_potential_energy += m * gravity * (pos[1] + self.env_border_size)
        return total_lj_energy + total_kinetic_energy + total_potential_energy

    def run(mut self):
        while not self.displayer.should_close():
            for _ in range(4):
            # var t1: Int = perf_counter_ns()
            # self.simple_update()
                _ = self.verlet_update()
            # var x1: Int = (perf_counter_ns()-t1) / 1000
            # print("Sim time ", x1, "mics")
            # var t2 = perf_counter_ns()
            self.displayer.draw_OOP(self.particles)
            # var x2: Int = (perf_counter_ns()-t2) / 1000
            # print("Drawing time ", x2, "mics")
            # print("DELTA: ", abs(x1 - x2)/1000, "DRAWING" if x2>x1 else "SIM")
        self.displayer.close()



    