program test_error_function_speed
    use sdcode, only : aerf, aerf_hastings5, aerf_rational, aerf_hastings4

    real*8 :: true_val
    real*8 :: approx_val
    real*8 :: max_abs_error = 0.0
    real*8 :: max_rel_error = 0.0
    real*8 :: diff = 0.0
    real*8 :: min_value = -5
    real*8 :: max_value = 5
    real*8, dimension(100000000) :: values
    real*8 :: x
    real :: start, finish
    integer :: num_tests = 100000000
    character(len=10), dimension(4) :: func_names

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

    func_names = [character(len=10) :: "FMA", "Rational", "Hastings5", "Hastings4"]

    ! use random sampling to avoid branch predictor which the rational approximation relies heavily on.
    do i = 1, num_tests
        call random_number(x)
        values(i) = min_value + (max_value - min_value) * x
    end do

    ! we need to do something with approx_val to avoid the loops being optimized away
    do fi = 1, 4
        call cpu_time(start)
        do i = 1, num_tests
            approx_val = func_array(fi)%f(values(i))
        end do
        call cpu_time(finish)
        print '(a, " took ",f6.3," seconds with last value: ", f6.3)', func_names(fi), finish-start, approx_val
    end do

  end program test_error_function_speed