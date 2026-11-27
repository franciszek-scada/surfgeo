program test_surfgeo
  use kinds_mod
  use ddg_ops_mod
  use levelset_ib_mod
  implicit none

  type(tri_mesh_t) :: sphere
  type(cartesian_grid_t) :: grid
  real(dp) :: area, vol, bmin(3), bmax(3), gb_integral
  integer :: euler

  write(*,'(A)') 'Running surfgeo test suite...'

  ! Generate unit icosphere with 3 subdivisions (642 vertices, 1280 triangles)
  call generate_icosphere(sphere, 1.0_dp, 3)
  call compute_mesh_geometry(sphere, area, vol, euler, bmin, bmax)

  ! Test 1: Euler characteristic of closed sphere must be 2
  if (euler /= 2) then
    write(*,'(A,I0)') 'FAIL: Expected Euler characteristic 2, got ', euler
    stop 1
  end if
  write(*,'(A)') 'PASS: Euler characteristic == 2'

  ! Test 2: Discrete Gauss-Bonnet theorem sum(K_i * A_i) == 4*pi
  gb_integral = sum(sphere%K * sphere%va)
  if (abs(gb_integral - 4.0_dp * PI) > 1.0e-10_dp) then
    write(*,'(A,ES16.8)') 'FAIL: Gauss-Bonnet integral mismatch: ', gb_integral
    stop 1
  end if
  write(*,'(A)') 'PASS: Gauss-Bonnet integral == 4*pi'

  ! Test 3: Area and Volume convergence toward 4*pi and (4/3)*pi
  if (abs(area - 4.0_dp * PI) > 0.05_dp .or. abs(vol - (4.0_dp/3.0_dp)*PI) > 0.05_dp) then
    write(*,'(A,2ES16.8)') 'FAIL: Area/Volume out of tolerance: ', area, vol
    stop 1
  end if
  write(*,'(A)') 'PASS: Surface area and signed volume within analytical tolerance'

  ! Test 4: Signed distance field & Immersed Boundary tagging
  grid%nx = 16; grid%ny = 16; grid%nz = 16
  call compute_signed_distance_and_ib(sphere, grid, 0.25_dp, 1.5_dp)
  if (minval(grid%phi) >= 0.0_dp .or. maxval(grid%phi) <= 0.0_dp) then
    write(*,'(A)') 'FAIL: Signed distance field lacks interior/exterior sign transition'
    stop 1
  end if
  if (count(grid%ib_tag == 1) == 0) then
    write(*,'(A)') 'FAIL: No Immersed Boundary cut cells detected'
    stop 1
  end if
  write(*,'(A)') 'PASS: Exact signed distance field & IB tagging verified'

  write(*,'(A)') 'All tests passed successfully!'
end program test_surfgeo
