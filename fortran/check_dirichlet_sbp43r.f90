! Driver for the generated restricted SBP(4,3) closure subroutine.
! For the free parameters (a0, a1, a2) = (q04, q14, l41) it prints the left-wall
! 5 x 7 block of D1 (unit spacing) and the largest violation of D1 x^k = k x^(k-1),
! k = 0..3, over the five boundary rows.
program check_dirichlet_sbp43r
    implicit none
    integer, parameter :: lwall = -100
    real(8) :: lhs(-4:6), rhs(-6:4), block(0:4, 0:6)
    real(8) :: a0, a1, a2, err, s, xi
    integer :: bpt, i, j, k, m

    a0 = 0.0d0
    a1 = -1.0d0
    a2 = 1.0d0

    block = 0.0d0
    do bpt = 1, 5
        i = bpt - 1
        call dirichlet_sbp(lwall, bpt, lhs, rhs, a0, a1, a2)
        do m = -i, 6 - i
            block(i, i + m) = lhs(m)
        end do
    end do

    err = 0.0d0
    do k = 0, 3
        do i = 0, 4
            s = 0.0d0
            do j = 0, 6
                s = s + block(i, j) * dble(j + 1)**k
            end do
            xi = dble(i + 1)
            if (k > 0) s = s - dble(k) * xi**(k - 1)
            err = max(err, abs(s))
        end do
    end do

    do i = 0, 4
        write (*, '(7f12.6)') block(i, :)
    end do
    write (*, '(a, es10.2)') 'max accuracy residual, k = 0..3: ', err
end program check_dirichlet_sbp43r
