
def return_arguments(*args, **kwargs):
    # Check if args are empty
    assert len(args) == 0
    
    # Filter out real_parameters, requested_orders
    del kwargs['real_parameters']
    del kwargs['requested_orders']
    
    # Ensure contour deformation is correct
    kwargs['contour_deformation_polynomial'] = 'F'
    kwargs['positive_polynomials'] = ['U']

    return kwargs

