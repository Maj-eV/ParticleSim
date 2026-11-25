from std.sys import simd_width_of


comptime W = simd_width_of[DType.float32]()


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
        var padded = round(((self.particle_count + 2*W -1)//W)*W)
        for _ in range(padded - self.particle_count):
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
            self.posx.unsafe_ptr().unsafe_store[width=W](i, px + dt*vx + (dt*dt/2)*ax)
            var py = self.posy.unsafe_ptr().unsafe_load[width=W](i)
            var vy = self.vely.unsafe_ptr().unsafe_load[width=W](i)
            var ay = self.accy.unsafe_ptr().unsafe_load[width=W](i)
            self.posy.unsafe_ptr().unsafe_store[width=W](i, py + dt*vy + (dt*dt/2)*ay)
            var pz = self.posz.unsafe_ptr().unsafe_load[width=W](i)
            var vz = self.velz.unsafe_ptr().unsafe_load[width=W](i)
            var az = self.accz.unsafe_ptr().unsafe_load[width=W](i)
            self.posz.unsafe_ptr().unsafe_store[width=W](i, pz + dt*vz + (dt*dt/2)*az)
    
    def calc_lj_forces_simple(mut self, params:ParticleData):
        for i in range(self.particle_count):
            var xi = self.posx[i]
            var yi = self.posy[i]
            var zi = self.posz[i]
            var fxi: Float32 = 0.0
            var fyi: Float32 = 0.0
            var fzi: Float32 = 0.0


            for j in range(i+1, self.particle_count, W):
                var px = self.posx.unsafe_ptr().unsafe_load[width = W](j)
                var py = self.posy.unsafe_ptr().unsafe_load[width = W](j)
                var pz = self.posz.unsafe_ptr().unsafe_load[width = W](j)
                var fx, fy, fz, _ = lj_block[W](xi,yi,zi,px,py,pz, params)

                fxi += fx.reduce_add()
                fyi += fy.reduce_add()
                fzi += fz.reduce_add()

                var old_jx =  self.accx.unsafe_ptr().unsafe_load[width = W](j)
                self.accx.unsafe_ptr().unsafe_store[width = W](j, old_jx - fx/params.mass)
                var old_jy =  self.accy.unsafe_ptr().unsafe_load[width = W](j)
                self.accy.unsafe_ptr().unsafe_store[width = W](j, old_jy - fy/params.mass)
                var old_jz =  self.accz.unsafe_ptr().unsafe_load[width = W](j)
                self.accz.unsafe_ptr().unsafe_store[width = W](j, old_jz - fz/params.mass)

            self.accx[i] += fxi / params.mass
            self.accy[i] += fyi / params.mass
            self.accz[i] += fzi / params.mass
    
    def update_verlet_vel_and_acc(mut self, dt:Float32):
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

    var r2 = dx*dx + dy*dy + dz*dz
    var min_r = params.sigma * 0.55
    var safe_r2 = max(r2, min_r * min_r)
# maska żeby wykluczyć i==j (r2==0) i r > r_cut
    var sr2 = (params.sigma*params.sigma) / safe_r2
    var sr6 = sr2 * sr2 * sr2
    var sr12 = sr6 * sr6
    var raw_energy = 4.0 * params.epsilon * (sr12 - sr6)
    var force_mag = 24.0 * params.epsilon * (2.0 * sr12 - sr6) / safe_r2

    var fx = mask.select(force_mag * dx, 0.0)
    var fy = mask.select(force_mag * dy, 0.0)
    var fz = mask.select(force_mag * dz, 0.0)
    var energy = mask.select(raw_energy, 0.0)

    return(fx,fy,fz,energy)


