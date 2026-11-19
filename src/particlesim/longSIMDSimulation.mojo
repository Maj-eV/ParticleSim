def long_simd_sim(particle_count:Int,dt:Float32, sigma:Float32, epsilon:Float32, mass:Float32):
    var pos_x: SIMD[DType.flaot32, particle_count + (8-particle_count%8)]
    var pos_y: SIMD[DType.flaot32, particle_count + (8-particle_count%8)]
    var pos_z: SIMD[DType.flaot32, particle_count + (8-particle_count%8)]

    var vel_x: SIMD[DType.flaot32, particle_count + (8-particle_count%8)]
    var vel_y: SIMD[DType.flaot32, particle_count + (8-particle_count%8)]
    var vel_z: SIMD[DType.flaot32, particle_count + (8-particle_count%8)]

    var acc_x: SIMD[DType.flaot32, particle_count + (8-particle_count%8)]
    var acc_y: SIMD[DType.flaot32, particle_count + (8-particle_count%8)]
    var acc_z: SIMD[DType.flaot32, particle_count + (8-particle_count%8)]

    


