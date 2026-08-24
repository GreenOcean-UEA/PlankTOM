module output

  use, intrinsic :: iso_fortran_env, only: sp => real32, dp => real64

  implicit none(type, external)
  private

  public output_variable

  interface output_variable
    module procedure output_var_2d, output_var_3d
  end interface output_variable

  contains

  subroutine output_var_2d_sp(var_name, var)

    character, intent(in) :: var_name(:)
    real(sp), intent(in) :: var(:,:)

    if(iom_use(var_name)) then
      iom_put(var_name, var)
    end if

    ! ENM/Eophis output will go here, e.g.
    ! if(enm_use(var_name)) then
    !   eophis_put(var_name, var)
    ! end if

  end subroutine output_var_2d_sp

  subroutine output_var_2d_dp(var_name, var)

    character, intent(in) :: var_name(:)
    real(dp), intent(in) :: var(:,:)

    if(iom_use(var_name)) then
      iom_put(var_name, var)
    end if

  end subroutine output_var_2d_dp

  subroutine output_var_3d_sp(var_name, var)

    character, intent(in) :: var_name(:)
    real(sp), intent(in) :: var(:,:,:)

    if(iom_use(var_name)) then
      iom_put(var_name, var)
    end if

  end subroutine output_var_3d_sp

  subroutine output_var_3d_dp(var_name, var)

    character, intent(in) :: var_name(:)
    real(dp), intent(in) :: var(:,:,:)

    if(iom_use(var_name)) then
      iom_put(var_name, var)
    end if

  end subroutine output_var_3d_dp

end module output
