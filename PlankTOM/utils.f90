module utils
    ! This module contains utility functions for the PlankTOM project
    implicit none(type, external)
    public

    contains
        function polynomial(x, coeffs) result(y)
            ! With coefficients a(1) ..., a(n), evaluate the polynomial
            ! y = a(1) + a(2)*x + a(3)*x**2 + ... + a(n)*x**(n-1)
            real :: y
            real, dimension(:), intent(in) :: coeffs
            real, intent(in) :: x
            integer :: i

            y  = coeffs(1)
            do i = 2, ubound(coeffs, 1)
              y = y + coeffs(i)*(x**(i-1))
            end do
        end function polynomial

        function horner_polynomial(x, coeffs) result(y)
            ! Horner's method for evaluating a polynomial at a given point x
            ! with coefficients a(1) ..., a(n) to yield
            ! y = a(1) + a(2)*x + a(3)*x**2 + ... + a(n)*x**(n-1)
            real :: y
            real, dimension(:), intent(in) :: coeffs
            real, intent(in) :: x
            integer :: i
            y = 0.0
            do i = ubound(coeffs, 1), lbound(coeffs, 1), -1
                    y = y * x + coeffs(i)
            end do
        end function horner_polynomial
end module utils
