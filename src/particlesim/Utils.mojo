import std.math
from .particleClass import Particle

def vector_length(coordinates: SIMD[DType.float32, 4]) -> Float32:
    return std.math.sqrt((coordinates**2).reduce_add())

def get_distance(p1: Particle, p2: Particle) -> Float32:
    var pos1 = p1.get_position()
    var pos2 = p2.get_position()
    var delta = pos1 - pos2
    delta[3] = 0
    return vector_length(delta)

def get_dist_vector(p1:Particle, p2:Particle) -> SIMD[DType.float32, 4]:
    var pos1 = p1.get_position()
    var pos2 = p2.get_position()
    var total = pos1 - pos2
    total[3] = 0
    return total

def get_normal_vector(p1:Particle, p2:Particle) -> SIMD[DType.float32, 4]:
    if get_distance(p1,p2) == 0:
        return SIMD[DType.float32, 4](0.0, 0.0, 0.0, 0.0)
    return get_dist_vector(p1,p2)/get_distance(p1,p2)

def lennard_jones(p1: Particle, p2: Particle,*,force:Bool = False) -> Float32:
    var s1 = p1.get_sigma()
    var s2 = p2.get_sigma()
    var e1 = p1.get_epsilon()
    var e2 = p2.get_epsilon()
    var avg_sigma = (s1+s2)/2
    var geo_avg_epsilon = std.math.sqrt(e1*e2)
    var distance = get_distance(p1, p2)
    # if distance > avg_sigma * 2.5:
    #     return 0.0
    # var min_dist = avg_sigma * 0.55
    # var safe_clamp = max(distance, min_dist)
    var pos_force = (avg_sigma/distance)**12
    var neg_force = (avg_sigma/distance)**6
    return 4 * geo_avg_epsilon * (pos_force - neg_force) if not force else 24 * geo_avg_epsilon * (2*neg_force-1) * neg_force/distance

def simple_wall_collision(box_size: Float32, mut p1: Particle):
    var coords = p1.get_position()
    var vel = p1.v_direction()
    var limit = box_size - 0.5 * p1.get_sigma()

    for axis in range(3):
        if coords[axis] > limit:
            coords[axis] = max(-limit, 2.0 * limit - coords[axis])
            if vel[axis] > 0.0:
                vel[axis] = -vel[axis]
        elif coords[axis] < -limit:
            coords[axis] = min(limit, -2.0 * limit - coords[axis])
            if vel[axis] < 0.0:
                vel[axis] = -vel[axis]

    p1.set_pos(coords)
    p1.set_vel_vector(vel)
