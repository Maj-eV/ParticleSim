from std.math import iota
from std.sys import simd_width_of


comptime W = simd_width_of[DType.float32]()
comptime K = 10000.0


@fieldwise_init
struct ParticleData(ImplicitlyCopyable):
    var sigma:Float32
    var epsilon:Float32
    var mass:Float32

@fieldwise_init
struct SimdEnv():
    var posx: List[Float32]
    var posy: List[Float32]
    var posz: List[Float32]
    var velx: List[Float32]
    var vely: List[Float32]
    var velz: List[Float32]
    var accx: List[Float32]
    var accy: List[Float32]
    var accz: List[Float32]
    var particle_count:Int

    def pad_data(mut self):
        # Potrzebny zapas co najmniej W elementów za particle_count, bo j = i + 1 nie jest wyrównane do W
        var padded = ((self.particle_count + 2 * W - 1) // W) * W
        for _ in range(padded - len(self.posx)):
            self.posx.append(0.0)
            self.posy.append(0.0)
            self.posz.append(0.0)
            self.velx.append(0.0)
            self.vely.append(0.0)
            self.velz.append(0.0)
            self.accx.append(0.0)
            self.accy.append(0.0)
            self.accz.append(0.0)



    def update_verlet_position(mut self, dt:Float32):
        for i in range(0, self.particle_count, W):
            var px = self.posx.unsafe_ptr().unsafe_load[width=W](i)
            var vx = self.velx.unsafe_ptr().unsafe_load[width=W](i)
            var ax = self.accx.unsafe_ptr().unsafe_load[width=W](i)
            self.posx.unsafe_ptr().unsafe_store[width=W](i, px + dt*vx + (dt*dt*0.5)*ax)
            var py = self.posy.unsafe_ptr().unsafe_load[width=W](i)
            var vy = self.vely.unsafe_ptr().unsafe_load[width=W](i)
            var ay = self.accy.unsafe_ptr().unsafe_load[width=W](i)
            self.posy.unsafe_ptr().unsafe_store[width=W](i, py + dt*vy + (dt*dt*0.5)*ay)
            var pz = self.posz.unsafe_ptr().unsafe_load[width=W](i)
            var vz = self.velz.unsafe_ptr().unsafe_load[width=W](i)
            var az = self.accz.unsafe_ptr().unsafe_load[width=W](i)
            self.posz.unsafe_ptr().unsafe_store[width=W](i, pz + dt*vz + (dt*dt*0.5)*az)

            self.velx.unsafe_ptr().unsafe_store[width=W](i, vx + dt*0.5*ax)
            self.vely.unsafe_ptr().unsafe_store[width=W](i, vy + dt*0.5*ay)
            self.velz.unsafe_ptr().unsafe_store[width=W](i, vz + dt*0.5*az)

            self.accx.unsafe_ptr().unsafe_store[width=W](i, SIMD[DType.float32,W](0.0))
            self.accy.unsafe_ptr().unsafe_store[width=W](i, SIMD[DType.float32,W](0.0))
            self.accz.unsafe_ptr().unsafe_store[width=W](i, SIMD[DType.float32,W](0.0))

    
    def calc_lj_forces_simple(mut self, params: ParticleData) -> Float32:
        var total_lj_energy: Float32 = 0.0
        var lanes = iota[DType.int32, W]()
        var n_i32 = Int32(self.particle_count)

        for i in range(self.particle_count):
            var xi = self.posx[i]
            var yi = self.posy[i]
            var zi = self.posz[i]
            var fxi: Float32 = 0.0
            var fyi: Float32 = 0.0
            var fzi: Float32 = 0.0

            for j in range(i + 1, self.particle_count, W):
                var px = self.posx.unsafe_ptr().unsafe_load[width=W](j)
                var py = self.posy.unsafe_ptr().unsafe_load[width=W](j)
                var pz = self.posz.unsafe_ptr().unsafe_load[width=W](j)
                var idx_mask = (SIMD[DType.int32, W](Int32(j)) + lanes).lt(n_i32)
                var fx, fy, fz, energy = lj_block[W](
                    xi, yi, zi, px, py, pz, params, idx_mask
                )

                fxi += fx.reduce_add()
                fyi += fy.reduce_add()
                fzi += fz.reduce_add()
                total_lj_energy += energy.reduce_add()

                var old_jx = self.accx.unsafe_ptr().unsafe_load[width=W](j)
                self.accx.unsafe_ptr().unsafe_store[width=W](j, old_jx - fx / params.mass)
                var old_jy = self.accy.unsafe_ptr().unsafe_load[width=W](j)
                self.accy.unsafe_ptr().unsafe_store[width=W](j, old_jy - fy / params.mass)
                var old_jz = self.accz.unsafe_ptr().unsafe_load[width=W](j)
                self.accz.unsafe_ptr().unsafe_store[width=W](j, old_jz - fz / params.mass)

            self.accx[i] += fxi / params.mass
            self.accy[i] += fyi / params.mass
            self.accz[i] += fzi / params.mass

        return total_lj_energy
    
    def update_verlet_vel_and_acc(mut self, dt:Float32, gravity: Float32,box_limit:Float32, params: ParticleData) -> Tuple[Float32, Float32]:
        var limit = box_limit -0.5 * params.sigma
        var inv_mass = 1.0/params.mass
        var lanes = iota[DType.int32, W]()
        var n_i32 = Int32(self.particle_count)

        var ek_sum = SIMD[DType.float32, W](0.0)
        var ep_wall_sum = SIMD[DType.float32, W](0.0)
        var ep_grav_sum = SIMD[DType.float32, W](0.0)

        for i in range(0, self.particle_count, W):
            var px = self.posx.unsafe_ptr().unsafe_load[width=W](i)
            var vx = self.velx.unsafe_ptr().unsafe_load[width=W](i)
            var ax = self.accx.unsafe_ptr().unsafe_load[width=W](i)
            var py = self.posy.unsafe_ptr().unsafe_load[width=W](i)
            var vy = self.vely.unsafe_ptr().unsafe_load[width=W](i)
            var ay = self.accy.unsafe_ptr().unsafe_load[width=W](i)
            var pz = self.posz.unsafe_ptr().unsafe_load[width=W](i)
            var vz = self.velz.unsafe_ptr().unsafe_load[width=W](i)
            var az = self.accz.unsafe_ptr().unsafe_load[width=W](i)

            ay-=gravity

            var d_pos_x = max(px - limit, Float32(0.0))
            var d_neg_x = max(-limit - px, Float32(0.0))
            ax += K * (d_neg_x - d_pos_x) * inv_mass

            var d_pos_y = max(py - limit, Float32(0.0))
            var d_neg_y = max(-limit - py, Float32(0.0))
            ay += K * (d_neg_y - d_pos_y) * inv_mass

            var d_pos_z = max(pz - limit, Float32(0.0))
            var d_neg_z = max(-limit - pz, Float32(0.0))
            az += K * (d_neg_z - d_pos_z) * inv_mass

            self.accx.unsafe_ptr().unsafe_store[width=W](i, ax)
            self.accy.unsafe_ptr().unsafe_store[width=W](i, ay)
            self.accz.unsafe_ptr().unsafe_store[width=W](i, az)

            var vx_new = vx + Float32(0.5) * dt * ax
            var vy_new = vy + Float32(0.5) * dt * ay
            var vz_new = vz + Float32(0.5) * dt * az

            self.velx.unsafe_ptr().unsafe_store[width=W](i, vx_new)
            self.vely.unsafe_ptr().unsafe_store[width=W](i, vy_new)
            self.velz.unsafe_ptr().unsafe_store[width=W](i, vz_new)

            var mask = (SIMD[DType.int32, W](Int32(i)) + lanes).lt(n_i32)

            var v2 = vx_new * vx_new + vy_new * vy_new + vz_new * vz_new
            ek_sum += mask.select(v2, 0.0)

            var d2 = (
                d_pos_x * d_pos_x + d_neg_x * d_neg_x
                + d_pos_y * d_pos_y + d_neg_y * d_neg_y
                + d_pos_z * d_pos_z + d_neg_z * d_neg_z
            )
            ep_wall_sum += mask.select(d2, 0.0)
            ep_grav_sum += mask.select(py, 0.0)

        var kinetic_energy = Float32(0.5) * params.mass * ek_sum.reduce_add()
        var potential_energy = (Float32(0.5) * K * ep_wall_sum.reduce_add() + params.mass * gravity * ep_grav_sum.reduce_add())

        return kinetic_energy, potential_energy
    

    def step(mut self, dt:Float32,gravity:Float32,box_limit:Float32,params:ParticleData) -> None:
        self.update_verlet_position(dt)
        _ = self.calc_lj_forces_simple(params)
        _, _ = self.update_verlet_vel_and_acc(dt, gravity,box_limit,params)





def lj_block[width: Int](
    xi:Float32, yi:Float32, zi:Float32,
    px: SIMD[DType.float32, width],
    py: SIMD[DType.float32, width],
    pz: SIMD[DType.float32, width],
    params: ParticleData,
    mask: SIMD[DType.bool, width]
) -> Tuple[
    SIMD[DType.float32, width],
    SIMD[DType.float32, width],
    SIMD[DType.float32, width],
    SIMD[DType.float32, width]
]:
    var dx = xi - px
    var dy = yi - py
    var dz = zi - pz

    var r2 = dx * dx + dy * dy + dz * dz
    var r_cut = Float32(3.0) * params.sigma
    var r_cut2 = r_cut * r_cut
    var active_mask = mask & r2.gt(Float32(0.0)) & r2.lt(r_cut2)

    var safe_r2 = max(r2, Float32(0.5)*params.sigma*params.sigma)
    var sr2 = (params.sigma * params.sigma) / safe_r2
    var sr6 = sr2 * sr2 * sr2
    var sr12 = sr6 * sr6

    comptime INV_RC6: Float32 = 1.0 / 729.0
    comptime INV_RC12: Float32 = INV_RC6 * INV_RC6
    var raw_energy = Float32(4.0) * params.epsilon * ((sr12 - sr6) - (INV_RC12 - INV_RC6))
    var force_mag = Float32(24.0) * params.epsilon * (Float32(2.0) * sr12 - sr6) / safe_r2

    var fx = active_mask.select(force_mag * dx, Float32(0.0))
    var fy = active_mask.select(force_mag * dy, Float32(0.0))
    var fz = active_mask.select(force_mag * dz, Float32(0.0))
    var energy = active_mask.select(raw_energy, Float32(0.0))

    return (fx, fy, fz, energy)


