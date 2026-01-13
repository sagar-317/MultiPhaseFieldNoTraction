using Gridap
using GridapGmsh
using Gridap.TensorValues
using LineSearches: BackTracking
using Plots 
using LinearAlgebra
import Random
using DelimitedFiles
using Gridap.Geometry

model = GmshDiscreteModel("horizontal_vband.msh")
# writevtk(model,"sq_symm")
order = 1
reffe = ReferenceFE(lagrangian,Float64,order)
V0 = TestFESpace(model,reffe;  conformity=:H1, dirichlet_tags=["notch","pts"]) 
dh_out = zero(V0)
l = 0.04  
ls = l
c = 2.0   #normalization
β = 0
w = 1.0
g(x) = 1.0
# α = d^2 and c = 4.0 * ∫(sqrt(α(x))dx) --------- limit from 0 to 1
Ug = TrialFESpace(V0,g)
degree = 2
Ω = Triangulation(model)
dΩ = Measure(Ω,degree)
angle_pref = Float64[]
Gamma_d = Float64[]
Gamma_d1 = Float64[]
Gamma_d2 = Float64[]
Gamma_d3 = Float64[]
Gamma_dInv = Float64[]

# Creating vertical band for integration of γd   
labels = get_face_labeling(model)
vbandID = get_tag_from_name(labels,"vband")
Λ = Triangulation(model, tags = vbandID)
dΛ = Measure(Λ,degree)

function project(q,model,dΩ,order)
    reffe = ReferenceFE(lagrangian,Float64,order)
    V = FESpace(model,reffe,conformity=:L2)
    a(u,v) = ∫( u*v )*dΩ
    l(v) = ∫( v*q )*dΩ
    op = AffineFEOperator(a,l,V,V)
    qh = solve(op)
    qh
end
# dPrev = CellState(0.0, dΩ)
# dh0 = project(dPrev,model,dΩ,order)
# x0 = zeros(Float64,num_free_dofs(V0))
# dh = FEFunction(Ug,x0)
dh0 = zero(V0)


for i = 0:72
    deg = 5.0*i
    θ = deg*(π/180)
    Mp = VectorValue(cos(θ),sin(θ))
    M = VectorValue(cos(θ+π/2),sin(θ+π/2))
    # Phase Field Problem--------------------------------------------------------
    a(d,ϕ) = (M⊗Mp)⊙(∇(d)⊗∇(d))
    b(d,ϕ) = (M⊗Mp)⊙((∇(ϕ))⊗∇(d) + (∇(d))⊗∇(ϕ))
    a_der(d,du) = (M⊗Mp)⊙((∇(du))⊗∇(d) + (∇(d))⊗∇(du))
    b_der(du,ϕ) = (M⊗Mp)⊙((∇(du))⊗∇(ϕ) + (∇(ϕ))⊗∇(du))
    # Residual Calculation-------------------------------------------------------
    f2(d,ϕ) = ∫(2.0*d*ϕ/(ls*c) + w*2.0*ls*∇(ϕ)⋅∇(d)/c)*dΩ
    f3(d,ϕ) = ∫(2.0*β*l*l*l*( a(d,ϕ) * b(d,ϕ)/c ))*dΩ
    resi(d,ϕ) = f2(d,ϕ) + f3(d,ϕ)
    # Jacobian Calculation-------------------------------------------------------
    j2(du,ϕ) = ∫( du*ϕ/(l*c)+ w*2.0*l*∇(du)⋅∇(ϕ)/c )*dΩ
    j3(d,du,ϕ) = ∫( 2.0*β*l*l*l*(a_der(d,du)*b(d,ϕ)/c) )*dΩ  
    j4(d,du,ϕ) = ∫( 2.0*β*l*l*l*(a(d,ϕ)*b_der(du,ϕ))/c )*dΩ
    jaco(d,du,ϕ) = j2(du,ϕ) + j3(d,du,ϕ) + j4(d,du,ϕ)
    # constructing an fe operator, non linear type, 
    # takes res, jac and test and trial spaces as arguments
    op_pf = FEOperator(resi,jaco,Ug,V0)
    # construction of fe solver
    # NLsolver interanlly calls nlsolve, newton-raphson selected
    nls = NLSolver(method=:trust_region, show_trace=true,
    linesearch = BackTracking(),iterations = 50)
    solver = FESolver(nls)
    # intitial guess is a random fe function vector
    # Random.seed!(1234)
    # x = rand(Float64, num_free_dofs(Ug))
    # dh0 = FEFunction(Ug,x)
    cache = nothing
    dh,cache = solve!(dh0,solver,op_pf,cache)
    # Calculating Integral of crack are density functional.
    gd = ∇(dh)
    γd = (dh*dh)/(c*l) + w*l*(gd⋅gd)/c + β*l*l*l*((M⋅gd)*(Mp⋅gd))*((M⋅gd)*(Mp⋅gd))/c
    if (mod(deg,30) == 0)
        writevtk(Ω,"vband_beta=$(β)_$(lpad(deg,3,'0'))",cellfields=["γd"=>γd,"dh"=>dh,"grad_d"=>gd])
    end
    Γd = sum(∫((dh*dh)/(c*l) + w*l*(gd⋅gd)/c + β*l*l*l*((M⋅gd)*(Mp⋅gd))*((M⋅gd)*(Mp⋅gd)/c))*dΛ)
    Γd1 = sum(∫((dh*dh)/(c*l))*dΛ)
    Γd2 = sum(∫(w*l*(gd⋅gd)/c)*dΛ)
    Γd3 = sum(∫(β*l*l*l*((M⋅gd)*(Mp⋅gd))*((M⋅gd)*(Mp⋅gd)/c))*dΛ)   # anisotropic part of gamma to check ita variation
    ΓdInv = 1/(Γd)
    print("\n angle =  ")
    display(deg)
    # print("\n Γd =  ")
    # display(Γd)
    # Since it is a comma separated file we need to,
    # to separate into a table of row and col
    push!(angle_pref,deg)
    push!(Gamma_d,Γd)
    push!(Gamma_d1,Γd1)
    push!(Gamma_d2,Γd2)
    push!(Gamma_d3,Γd3)
    push!(Gamma_dInv,ΓdInv)
end
# writedlm("gamma_r.csv",(angle_pref,Gamma_d),",  ")
# writedlm("gamma_r1.csv",(angle_pref,Gamma_d1),",   ")
# writedlm("gamma_r2.csv",(angle_pref,Gamma_d2),",   ")
# writedlm("gamma_r3.csv",(angle_pref,Gamma_d3),",   ")
writedlm("gamma_d_beta=$(β).csv",(angle_pref,Gamma_d1,Gamma_d2,Gamma_d3,Gamma_d,Gamma_dInv),",   ")