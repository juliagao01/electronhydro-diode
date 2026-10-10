# Probe: which Cartesian face tags are which, and how fast a channel solve is.
using Gridap, Gridap.Geometry
L, H = 3.0, 1.5
n = (60, 30)
model = CartesianDiscreteModel((0.0, L, -H/2, H/2), n)
labels = get_face_labeling(model)
for t in 1:8
    Γ = BoundaryTriangulation(model, tags=t)
    dΓ = Measure(Γ, 2)
    len = sum(∫(1.0)*dΓ)
    cx = sum(∫(x->x[1])*dΓ)/len; cy = sum(∫(x->x[2])*dΓ)/len
    println("tag $t: length=$(round(len,digits=3)) centroid=($(round(cx,digits=3)), $(round(cy,digits=3)))")
end
