program surfgeo
  use kinds_mod
  use mesh_io_mod
  use ddg_ops_mod
  use levelset_ib_mod
  implicit none

  character(len=256) :: cmd, arg1, arg2, arg3
  type(tri_mesh_t) :: mesh
  type(cartesian_grid_t) :: grid
  real(dp) :: area, vol, bmin(3), bmax(3), rad, band
  integer :: euler, ierr, n_sub, iters, ngrid, n_fluid, n_solid, n_ib

  if (command_argument_count() < 1) then
    call print_help()
    stop 1
  end if

  call get_command_argument(1, cmd)

  select case (trim(cmd))
  case ('--help', '-h', 'help')
    call print_help()

  case ('--version', '-v')
    write(*,'(A)') 'surfgeo 0.1.0'

  case ('gen-sphere')
    call get_command_argument(2, arg1)
    if (len_trim(arg1) == 0) then
      write(*,'(A)') 'Usage: surfgeo gen-sphere <output.obj> [radius=1.0] [subdivisions=3]'
      stop 1
    end if
    rad = 1.0_dp; n_sub = 3
    if (command_argument_count() >= 3) then
      call get_command_argument(3, arg2); read(arg2, *) rad
    end if
    if (command_argument_count() >= 4) then
      call get_command_argument(4, arg3); read(arg3, *) n_sub
    end if
    call generate_icosphere(mesh, rad, n_sub)
    call write_obj(arg1, mesh, .false.)
    write(*,'(A,I0,A,I0,A,A)') 'Generated icosphere (V=', mesh%nv, ', F=', mesh%nf, ') -> ', trim(arg1)

  case ('info')
    call get_command_argument(2, arg1)
    if (len_trim(arg1) == 0) then
      write(*,'(A)') 'Usage: surfgeo info <mesh.obj|mesh.stl>'
      stop 1
    end if
    call load_mesh(arg1, mesh, ierr)
    if (ierr /= 0) stop 2
    call compute_mesh_geometry(mesh, area, vol, euler, bmin, bmax)

    write(*,'(A)') '=== Mesh & Discrete Differential Geometry Summary ==='
    write(*,'(A,I0,A,I0,A,I0)') 'Topology     : V = ', mesh%nv, ', F = ', mesh%nf, ', Euler Chi = ', euler
    write(*,'(A,3F12.6)')       'BBox Min     : ', bmin
    write(*,'(A,3F12.6)')       'BBox Max     : ', bmax
    write(*,'(A,ES16.8)')       'Surface Area : ', area
    write(*,'(A,ES16.8)')       'Signed Volume: ', vol
    write(*,'(A,ES16.8,A,ES16.8)') 'Mean Curv H  : min = ', minval(mesh%H), ', max = ', maxval(mesh%H)
    write(*,'(A,ES16.8,A,ES16.8)') 'Gauss Curv K : min = ', minval(mesh%K), ', max = ', maxval(mesh%K)
    write(*,'(A,ES16.8,A,ES16.8)') 'Integral K dA: ', sum(mesh%K * mesh%va), ' (Gauss-Bonnet 2*pi*Chi = ', TWO_PI * euler, ')'

  case ('curv')
    call get_command_argument(2, arg1)
    call get_command_argument(3, arg2)
    if (len_trim(arg1) == 0 .or. len_trim(arg2) == 0) then
      write(*,'(A)') 'Usage: surfgeo curv <input.obj|stl> <output.vtk>'
      stop 1
    end if
    call load_mesh(arg1, mesh, ierr)
    if (ierr /= 0) stop 2
    call compute_mesh_geometry(mesh, area, vol, euler, bmin, bmax)
    call write_vtk_polydata(arg2, mesh)
    write(*,'(A,A)') 'Exported surface curvature fields (H, K, normals) -> ', trim(arg2)

  case ('smooth')
    call get_command_argument(2, arg1)
    call get_command_argument(3, arg2)
    if (len_trim(arg1) == 0 .or. len_trim(arg2) == 0) then
      write(*,'(A)') 'Usage: surfgeo smooth <input.obj|stl> <output.obj> [iterations=15]'
      stop 1
    end if
    iters = 15
    if (command_argument_count() >= 4) then
      call get_command_argument(4, arg3); read(arg3, *) iters
    end if
    call load_mesh(arg1, mesh, ierr)
    if (ierr /= 0) stop 2
    call taubin_smooth(mesh, iters, 0.5_dp, -0.53_dp)
    call compute_mesh_geometry(mesh, area, vol, euler, bmin, bmax)
    call write_obj(arg2, mesh, .true.)
    write(*,'(A,I0,A,A)') 'Applied ', iters, ' Taubin smoothing passes -> ', trim(arg2)

  case ('levelset-ib')
    call get_command_argument(2, arg1)
    call get_command_argument(3, arg2)
    if (len_trim(arg1) == 0 .or. len_trim(arg2) == 0) then
      write(*,'(A)') 'Usage: surfgeo levelset-ib <input.obj|stl> <output.vtk> [grid_res=48] [ib_band_cells=1.5]'
      stop 1
    end if
    ngrid = 48; band = 1.5_dp
    if (command_argument_count() >= 4) then
      call get_command_argument(4, arg3); read(arg3, *) ngrid
    end if
    if (command_argument_count() >= 5) then
      call get_command_argument(5, arg3); read(arg3, *) band
    end if

    call load_mesh(arg1, mesh, ierr)
    if (ierr /= 0) stop 2
    call compute_mesh_geometry(mesh, area, vol, euler, bmin, bmax)

    grid%nx = ngrid; grid%ny = ngrid; grid%nz = ngrid
    call compute_signed_distance_and_ib(mesh, grid, 0.25_dp, band)
    call write_vtk_grid(arg2, grid)

    n_fluid = count(grid%ib_tag == 0)
    n_solid = count(grid%ib_tag == -1)
    n_ib    = count(grid%ib_tag == 1)
    write(*,'(A,3(I0,A))') 'Computed Level-Set & IB grid (', ngrid, 'x', ngrid, 'x', ngrid, ')'
    write(*,'(A,I0,A,I0,A,I0)') 'Cell Tags    : Fluid = ', n_fluid, ', Solid = ', n_solid, ', IB Band = ', n_ib
    write(*,'(A,A)') 'Exported VTK Structured Points -> ', trim(arg2)

  case default
    write(*,'(A,A)') 'Unknown command: ', trim(cmd)
    call print_help()
    stop 1
  end select

contains

  subroutine print_help()
    write(*,'(A)') 'surfgeo - Discrete Differential Geometry, Level-Set & Immersed Boundary CLI'
    write(*,'(A)') ''
    write(*,'(A)') 'Commands:'
    write(*,'(A)') '  gen-sphere <out.obj> [R] [subdiv]        Generate subdivided icosphere test mesh'
    write(*,'(A)') '  info <mesh.obj|stl>                      Compute area, volume, Euler char, H & K stats'
    write(*,'(A)') '  curv <in.obj|stl> <out.vtk>              Export H, K, and vertex normals to VTK PolyData'
    write(*,'(A)') '  smooth <in.obj|stl> <out.obj> [iters]    Volume-preserving Taubin (lambda|mu) smoothing'
    write(*,'(A)') '  levelset-ib <in.obj|stl> <out.vtk> [N] [band]  Generate exact SDF & IB cell classification'
    write(*,'(A)') '  --version, -v                            Print version information'
    write(*,'(A)') '  --help, -h                               Print this help message'
  end subroutine print_help

end program surfgeo
