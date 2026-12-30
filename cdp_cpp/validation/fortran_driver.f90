program cdp_fortran_reference
    implicit none
    integer :: nprops, ncases, nstates
    integer :: caseIndex, step, i, j, status
    integer :: inputUnit, outputUnit
    real*8, allocatable :: props(:)
    real*8 :: stress(3), strain0(3), strain1(3), dstran(3)
    real*8 :: statev(27), tangent(3,3), timeStep
    common /cdp_driver_time/ timeStep
    character(len=1024) :: inputPath, outputPath
    external :: psumat, cdp_dtime

    call get_command_argument(1, inputPath)
    call get_command_argument(2, outputPath)
    inputUnit = 10
    outputUnit = 11
    open(unit=inputUnit, file=trim(inputPath), status='old', action='read')
    open(unit=outputUnit, file=trim(outputPath), status='replace', action='write')
    read(inputUnit, *) nprops
    allocate(props(nprops))
    read(inputUnit, *) props
    read(inputUnit, *) ncases
    do caseIndex = 1, ncases
        read(inputUnit, *) nstates
        stress = 0.0d0
        strain0 = 0.0d0
        strain1 = 0.0d0
        dstran = 0.0d0
        statev = 0.0d0
        tangent = 0.0d0
        timeStep = 0.0d0
        call psumat(27, nprops, props, stress, strain0, strain1, dstran, statev, tangent, status)
        if (status .ne. 0) error stop 1
        timeStep = 0.05d0
        do step = 1, nstates
            read(inputUnit, *) strain1
            dstran = strain1 - strain0
            call psumat(27, nprops, props, stress, strain0, strain1, dstran, statev, tangent, status)
            if (status .ne. 0) then
                write(*, *) 'CDP update failed: case=', caseIndex, ', step=', step
                error stop 2
            end if
            write(outputUnit, '(39(ES26.17,1X))') strain1, stress, &
                ((tangent(i,j), j=1,3), i=1,3), statev
            strain0 = strain1
        end do
    end do
    close(inputUnit)
    close(outputUnit)
end program cdp_fortran_reference

subroutine cdp_dtime(dtime)
    implicit none
    real*8 :: dtime, timeStep
    common /cdp_driver_time/ timeStep
    dtime = timeStep
end subroutine cdp_dtime
