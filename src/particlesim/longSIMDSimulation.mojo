from std.algorithm.functional import vectorize
from std.memory.alloc import alloc, dealloc, Layout
from std.sys import simd_width_of

def long_simd_sim(particle_count:Int,dt:Float32, sigma:Float32, epsilon:Float32, mass:Float32):

    comptime simd_width = simd_width_of[DType.float32]()

    var allocation = alloc(Layout[Int32](count=particle_count))

    def closure[width: Int]():

    


