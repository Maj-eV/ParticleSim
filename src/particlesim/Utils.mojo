from particleClass import Force

def normalize_force(force: Force):
    var data: SIMD[.float32, 4] = force.details()
    var force_sum = data[0] + data[1] + data[2]
    for i in range(3):
        data[i] /= force_sum
    


