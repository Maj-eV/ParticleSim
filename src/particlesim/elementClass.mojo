from std.math import sqrt

struct Element(ImplicitlyCopyable):
    var name: String
    var crit_temp: Float32
    var crit_press: Float32

    def __init__(out self, name: String, crit_press:Float32, crit_temp:Float32):
        self.crit_press = crit_press
        self.crit_temp =  crit_temp
        self.name = name
        print("EPSILON",self.get_epsilon())
        print("SIGMA",self.get_sigma())

    def get_epsilon(self) -> Float32:
        var kb_molecular: Float32 = 0.83144626
        return 0.77 * self.crit_temp * kb_molecular * 10.0#0.77
    
    def get_sigma(self) -> Float32:
        return 2.44 * ((self.crit_temp/self.crit_press)**Float32(1.0/3.0)) * 5.0 #2.44
    
    def get_name(self) -> String:
        return self.name
    

