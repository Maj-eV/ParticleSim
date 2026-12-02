from std.math import sqrt

struct Element(ImplicitlyCopyable):
    var name: String
    var crit_temp: Float32
    var crit_press: Float32
    var sigma: Float32
    var epsilon: Float32

    # TODO
    # Ogarnij parametry dla mieszanin

    def __init__(out self, name: String, crit_press:Float32, crit_temp:Float32):
        self.crit_press = crit_press
        self.crit_temp = crit_temp
        self.name = name
        var kb_molecular: Float32 = 0.83144626
        self.epsilon = 0.77 * self.crit_temp * kb_molecular * 10.0
        self.sigma = 2.44 * ((self.crit_temp/self.crit_press)**Float32(1.0/3.0)) * 5.0
        print("EPSILON", self.epsilon)
        print("SIGMA", self.sigma)

    def get_epsilon(self) -> Float32:
        return self.epsilon
    
    def get_sigma(self) -> Float32:
        return self.sigma
    
    def get_name(self) -> String:
        return self.name
    

