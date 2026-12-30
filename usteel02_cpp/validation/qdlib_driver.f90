program usteel02_qdlib_reference
    implicit none
    integer :: inputUnit, outputUnit, step, nstates
    real*8 :: props(3), statev(4), stress, tangent
    real*8 :: strain, previousStrain, dstrain
    character(len=1024) :: inputPath, outputPath
    external :: umat_clough

    call get_command_argument(1, inputPath)
    call get_command_argument(2, outputPath)
    inputUnit = 10
    outputUnit = 11
    open(unit=inputUnit, file=trim(inputPath), status='old', action='read')
    open(unit=outputUnit, file=trim(outputPath), status='replace', action='write')
    read(inputUnit, *) props
    read(inputUnit, *) nstates
    statev = 0.0d0
    stress = 0.0d0
    tangent = props(1)
    strain = 0.0d0
    previousStrain = 0.0d0
    dstrain = 0.0d0
    call umat_clough(props, statev, strain, dstrain, stress, tangent, .true.)
    do step = 1, nstates
        read(inputUnit, *) strain
        dstrain = strain - previousStrain
        call umat_clough(props, statev, previousStrain, dstrain, stress, tangent, .false.)
        write(outputUnit, '(7(ES26.17,1X))') strain, stress, tangent, statev
        previousStrain = strain
    end do
    close(inputUnit)
    close(outputUnit)
end program usteel02_qdlib_reference
