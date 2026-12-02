from .longSIMDSimulation import SimdEnv, W, ParticleData, lj_block
from std.math import iota


struct SpatialGrid():
    var grid_dim: Int
    var num_cells: Int
    var box_limit: Float32
    var inv_cell_size: Float32
    var cell_count: List[Int32]
    var cell_start: List[Int32]
    var cell_cursor: List[Int32]
    var particle_cell: List[Int32]

    var tmpx: List[Float32]
    var tmpy: List[Float32]
    var tmpz: List[Float32]
    var tmpvx: List[Float32]
    var tmpvy: List[Float32]
    var tmpvz: List[Float32]
    var buf_x: List[Float32]
    var buf_y: List[Float32]
    var buf_z: List[Float32]

    def __init__(out self, box_limit:Float32, r_cut: Float32, particle_count:Int):
        self.grid_dim = max(1, Int(2*box_limit/r_cut))
        self.num_cells = self.grid_dim**3
        self.box_limit = box_limit
        self.inv_cell_size = Float32(self.grid_dim) / (2.0*self.box_limit)
        self.cell_count = []
        self.cell_start = []
        self.cell_cursor = []
        self.particle_cell = []
        self.tmpx = []
        self.tmpy = []
        self.tmpz = []
        self.tmpvx = []
        self.tmpvy = []
        self.tmpvz = []
        self.buf_x = List[Float32](length=2048, fill=0.0)
        self.buf_y = List[Float32](length=2048, fill=0.0)
        self.buf_z = List[Float32](length=2048, fill=0.0)
        for _ in range(self.num_cells):
            self.cell_count.append(0)
            self.cell_start.append(0)
            self.cell_cursor.append(0)
        for _ in range(particle_count):
            self.particle_cell.append(0)
        self.cell_start.append(0)
        var padded = ((particle_count + 2 * W -1)//W)*W
        for _ in range(padded):
            self.tmpx.append(0.0)
            self.tmpy.append(0.0)
            self.tmpz.append(0.0)
            self.tmpvx.append(0.0)
            self.tmpvy.append(0.0)
            self.tmpvz.append(0.0)
        
    def rebuild(mut self, mut env: SimdEnv):

        # NOTE
        # W każdej pętli zmienna c oznacza cell czyli komórke. W skrócie w praktyce iterujemy po komórkach gridu.

        
        for c in range(self.num_cells):
            self.cell_count[c] = 0
        

        # Przeliczenie przynależności do komórek i zliczenie liczności w komórkach
        
        for i in range(env.particle_count):
            var cx = max(0, min(self.grid_dim - 1, Int((env.posx[i] + self.box_limit) * self.inv_cell_size)))
            var cy = max(0, min(self.grid_dim - 1, Int((env.posy[i] + self.box_limit) * self.inv_cell_size)))
            var cz = max(0, min(self.grid_dim - 1, Int((env.posz[i] + self.box_limit) * self.inv_cell_size)))
            var cid = cx + cy * self.grid_dim + cz*self.grid_dim*self.grid_dim

            self.particle_cell[i] = Int32(cid)
            self.cell_count[cid] += 1
        
        # Wyznaczenie granic komórek (indeksowo) i oznaczenie indeksu końca w cell_start

        var running: Int32 = 0
        for c in range(self.num_cells):
            self.cell_start[c] = running
            self.cell_cursor[c] = running
            running+=self.cell_count[c]
        self.cell_start[self.num_cells] = running

        # Układamy cząstki wzgledem indeksów komórek z pomocą buforów tymczasowych z paddingiem

        for i in range(env.particle_count):
            var cid = Int(self.particle_cell[i])
            var dst = Int(self.cell_cursor[cid])
            self.cell_cursor[cid] += 1
            self.tmpx[dst] = env.posx[i]
            self.tmpy[dst] = env.posy[i]
            self.tmpz[dst] = env.posz[i]
            self.tmpvx[dst] = env.velx[i]
            self.tmpvy[dst] = env.vely[i]
            self.tmpvz[dst] = env.velz[i]

        # Wykonujemy swap całych nowych list

        swap(env.posx, self.tmpx)
        swap(env.posy, self.tmpy)
        swap(env.posz, self.tmpz)
        swap(env.velx, self.tmpvx)
        swap(env.vely, self.tmpvy)
        swap(env.velz, self.tmpvz)
    
    def calc_lj_forces_grid(self, mut env: SimdEnv, params:ParticleData) -> Float32:
        # TODO
        # Trzeba zmienić ten kod tak, żeby stosował siły tylko na cząstki w sąsiadujących komórkach gridu

        var total_lj_energy: Float32 = 0.0
        var lanes = iota[DType.int32, W]()
        var n_i32 = Int32(env.particle_count)

        for i in range(env.particle_count):
            var xi = env.posx[i]
            var yi = env.posy[i]
            var zi = env.posz[i]
            var fxi: Float32 = 0.0
            var fyi: Float32 = 0.0
            var fzi: Float32 = 0.0

            # TODO
            # Trzeba zmieić dokładnie tą pętle
            # Prawdopodopnie trzeba zrobić sub-vector do którego wciągnie się wszystkie cząsteczki z sąsiadujących gridów
            # Jak zrobic to w jak najmniejszsej złożoności obliczeniowej??


            for j in range(i + 1, env.particle_count, W):
                var px = env.posx.unsafe_ptr().unsafe_load[width=W](j)
                var py = env.posy.unsafe_ptr().unsafe_load[width=W](j)
                var pz = env.posz.unsafe_ptr().unsafe_load[width=W](j)
                var idx_mask = (SIMD[DType.int32, W](Int32(j)) + lanes).lt(n_i32)
                var fx, fy, fz, energy = lj_block[W](
                    xi, yi, zi, px, py, pz, params, idx_mask
                )

                fxi += fx.reduce_add()
                fyi += fy.reduce_add()
                fzi += fz.reduce_add()
                total_lj_energy += energy.reduce_add()

                var old_jx = env.accx.unsafe_ptr().unsafe_load[width=W](j)
                env.accx.unsafe_ptr().unsafe_store[width=W](j, old_jx - fx / params.mass)
                var old_jy = env.accy.unsafe_ptr().unsafe_load[width=W](j)
                env.accy.unsafe_ptr().unsafe_store[width=W](j, old_jy - fy / params.mass)
                var old_jz = env.accz.unsafe_ptr().unsafe_load[width=W](j)
                env.accz.unsafe_ptr().unsafe_store[width=W](j, old_jz - fz / params.mass)

            env.accx[i] += fxi / params.mass
            env.accy[i] += fyi / params.mass
            env.accz[i] += fzi / params.mass

        return total_lj_energy

    def calc_lj_forces_with_grid(mut self, mut env: SimdEnv, params:ParticleData) -> Float32:
        var total_lj_energy: Float32 = 0.0
        var lanes = iota[DType.int32, W]()
        var inv_mass = 1.0/params.mass

        for cz in range(self.grid_dim):
            for cy in range(self.grid_dim):
                for cx in range(self.grid_dim):
                    # Allocating neighbouring cells into buffers
                    var cid = cx + self.grid_dim * cy + self.grid_dim*self.grid_dim*cz
                    var start_c = Int(self.cell_start[cid])
                    var end_c = Int(self.cell_start[cid+1])
                    if start_c == end_c:
                        continue
                    var m: Int = 0;
                    var nx_min = max(0, cx-1)
                    var nx_max = min(self.grid_dim -1, cx+1)
                    for dz in range(-1,2):
                        var nz = cz + dz
                        if nz < 0 or nz >= self.grid_dim:
                            continue
                        for dy in range(-1, 2):
                            var ny = cy+dy
                            if ny < 0 or ny >= self.grid_dim:
                                continue
                            var base = ny * self.grid_dim + nz* self.grid_dim*self.grid_dim
                            var start = Int(self.cell_start[nx_min+base])
                            var end = Int(self.cell_start[nx_max + base + 1])
                            var strip_len = end - start
                            if strip_len == 0:
                                continue
                            
                            while len(self.buf_x) < m + strip_len + W:
                                self.buf_x.append(0.0)
                                self.buf_y.append(0.0)
                                self.buf_z.append(0.0)
                            
                            for cell in range(0, strip_len, W):
                                self.buf_x.unsafe_ptr().unsafe_store[width=W](
                                    m+cell, env.posx.unsafe_ptr().unsafe_load[width=W](start+cell))
                                self.buf_y.unsafe_ptr().unsafe_store[width=W](
                                    m+cell, env.posy.unsafe_ptr().unsafe_load[width=W](start+cell))
                                self.buf_z.unsafe_ptr().unsafe_store[width=W](
                                    m+cell, env.posz.unsafe_ptr().unsafe_load[width=W](start+cell))
                            m+=strip_len
                    var m_i32 = Int32(m)

                    # Calculating forces
                    var i = start_c

                    while i+3 < end_c:
                        var xi = env.posx.unsafe_ptr().unsafe_load[width=4](i)
                        var yi = env.posy.unsafe_ptr().unsafe_load[width=4](i)
                        var zi = env.posz.unsafe_ptr().unsafe_load[width=4](i)
                        
                        var fxi = SIMD[DType.float32, 4](0.0)
                        var fyi = SIMD[DType.float32, 4](0.0)
                        var fzi = SIMD[DType.float32, 4](0.0)

                        for j in range(0, m, W):
                            var px = self.buf_x.unsafe_ptr().unsafe_load[width=W](j)
                            var py = self.buf_y.unsafe_ptr().unsafe_load[width=W](j)
                            var pz = self.buf_z.unsafe_ptr().unsafe_load[width=W](j)
                            var mask = (SIMD[DType.int32, W](Int32(j)) + lanes).lt(m_i32)

                            comptime for u in range(4):
                                var fx, fy, fz, e = lj_block[W](
                                    xi[u], yi[u], zi[u], px, py, pz, params, mask
                                )
                                fxi[u] += fx.reduce_add()
                                fyi[u] += fy.reduce_add()
                                fzi[u] += fz.reduce_add()
                                total_lj_energy += e.reduce_add()

                        env.accx.unsafe_ptr().unsafe_store[width=4](i, fxi * inv_mass)
                        env.accy.unsafe_ptr().unsafe_store[width=4](i, fyi * inv_mass)
                        env.accz.unsafe_ptr().unsafe_store[width=4](i, fzi * inv_mass)
                        i += 4

                    while i < end_c:
                        var xi = env.posx[i]
                        var yi = env.posy[i]
                        var zi = env.posz[i]
                        var fxi: Float32 = 0.0
                        var fyi: Float32 = 0.0
                        var fzi: Float32 = 0.0

                        for j in range(0, m, W):
                            var px = self.buf_x.unsafe_ptr().unsafe_load[width=W](j)
                            var py = self.buf_y.unsafe_ptr().unsafe_load[width=W](j)
                            var pz = self.buf_z.unsafe_ptr().unsafe_load[width=W](j)
                            var mask = (SIMD[DType.int32, W](Int32(j)) + lanes).lt(m_i32)

                            var fx, fy, fz, e = lj_block[W](
                                xi, yi, zi, px, py, pz, params, mask
                            )
                            fxi += fx.reduce_add()
                            fyi += fy.reduce_add()
                            fzi += fz.reduce_add()
                            total_lj_energy += e.reduce_add()

                        env.accx[i] = fxi * inv_mass
                        env.accy[i] = fyi * inv_mass
                        env.accz[i] = fzi * inv_mass
                        i += 1

        return total_lj_energy * 0.5




