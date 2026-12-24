module AquaTest

using CriticalPointRegions: CriticalPointRegions
using Aqua: Aqua
using Test: @testset

@testset "Aqua" begin
    Aqua.test_all(CriticalPointRegions)
end

end
