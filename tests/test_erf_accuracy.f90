program test_error_function_accuracy
    use sdcode, only : aerf, aerf_hastings5, aerf_rational, aerf_hastings4

    real*8 :: true_val
    real*8 :: approx_val
    real*8 :: max_abs_error = 0.0
    real*8 :: max_rel_error = 0.0
    real*8 :: diff = 0.0
    real*8 :: min_value = 0
    real*8 :: max_value = 8
    real*8, dimension(100000) :: values
    real*8 :: x
    real :: start, finish
    character(len=10), dimension(4) :: func_names
    integer :: num_tests = 100000
    integer :: io

    type pp
        procedure(func) ,pointer ,nopass :: f =>null()
    end type pp

    interface
        function func(x)
            real*8 :: func
            real*8, intent (in) :: x
        end function func
    end interface

    type(pp) :: func_array(4)

    func_array(1)%f => aerf
    func_array(2)%f => aerf_rational
    func_array(3)%f => aerf_hastings5
    func_array(4)%f => aerf_hastings4

    func_names = [character(len=10) :: "FMA", "Rational", "Hastings5","Hastings4"]

    do i = 1, num_tests
        values(i) = min_value + (max_value - min_value) / num_tests * i
    end do
    print'(a)',"function  absolute error  relative error"

    ! open(newunit=io, file="erf.csv", status="new", action="write")

    do fi = 1, 4
        max_abs_error = 0.0
        max_rel_error = 0.0
        do i = 1, num_tests
            x = values(i)
            true_val = erf(x)
            approx_val = func_array(fi)%f(x)
            
            diff = abs(true_val - approx_val)
            if (diff > max_abs_error .and. x /= 0.0) then
                max_abs_error = diff
            end if

            if (diff / true_val > max_rel_error .and. x /= 0.0) then
                max_rel_error = diff / true_val
            end if

            ! write(io, *) approx_val, diff

        end do
        print '(a,es13.4,es13.4)', func_names(fi), max_abs_error, max_rel_error
    end do

  end program test_error_function_accuracy