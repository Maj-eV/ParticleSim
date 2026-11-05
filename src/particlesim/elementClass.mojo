
struct Element(ImplicitlyCopyable):
    var name: String
    var crit_temp: Float32
    var crit_press: Float32

    def __init__(out self, name: String, crit_press:Float32, crit_temp:Float32):
        self.crit_press = crit_press
        self.crit_temp =  crit_temp
        self.name = name
    
    def get_epsilon(self) -> Float32:
        return 0.77 * self.crit_temp * 1.380649e-23
    
    def get_sigma(self) -> Float32:
        return 2.44 * ((self.crit_temp/self.crit_press)**(1/3))


