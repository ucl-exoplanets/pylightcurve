
import numpy as np
import pylightcurve as plc


def test_gaussian():

    data_x = np.arange(0, 10, 0.1)
    data_y = plc.gaussian(data_x, 100.0, 10.0, 5.0, 1.0) + np.random.normal(0, 0.1, len(data_x))

    results = plc.fit_gaussian(data_x, data_y)

    assert len(results) == 2
    assert round(results[0][0]) == 100
    assert round(results[0][1]) == 10
    assert round(results[0][2]) == 5
    assert round(results[0][3]) == 1

    results = plc.fit_gaussian(data_x, data_y, positive=True)

    assert len(results) == 2
    assert round(results[0][0]) == 100
    assert round(results[0][1]) == 10
    assert round(results[0][2]) == 5
    assert round(results[0][3]) == 1

    results = plc.fit_gaussian(data_x, data_y, positive=True, sampled=True, point_x=5, norm=1000, floor=100, sigma=1)

    assert len(results) == 2
    assert round(results[0][0]) in [999, 1000, 1001]
    assert round(results[0][1]) == 100
    assert round(results[0][2]) == 5
    assert round(results[0][3]) == 1

    data_x = np.arange(0, 10, 0.1)
    data_y = np.arange(0, 10, 0.1)
    data_x, data_y = np.meshgrid(data_x, data_y)
    data_z = plc.two_d_gaussian(data_x, data_y, 100, 10, 5, 5, 1, 1, 0) + np.random.normal(0, 0.1, data_x.shape)

    results = plc.fit_two_d_gaussian(data_x, data_y, data_z)

    assert len(results) == 2
    assert round(results[0][0]) == 100
    assert round(results[0][1]) == 10
    assert round(results[0][2]) == 5
    assert round(results[0][3]) == 5
    assert round(results[0][4]) == 1
    assert round(results[0][5]) == 1

    results = plc.fit_two_d_gaussian(data_x, data_y, data_z, positive=True)

    assert len(results) == 2
    assert round(results[0][0]) == 100
    assert round(results[0][1]) == 10
    assert round(results[0][2]) == 5
    assert round(results[0][3]) == 5
    assert round(results[0][4]) == 1
    assert round(results[0][5]) == 1

    results = plc.fit_two_d_gaussian(data_x, data_y, data_z, symmetric=True)

    assert len(results) == 2
    assert round(results[0][0]) == 100
    assert round(results[0][1]) == 10
    assert round(results[0][2]) == 5
    assert round(results[0][3]) == 5
    assert round(results[0][4]) == 1

    results = plc.fit_two_d_gaussian(data_x, data_y, data_z, positive=True, symmetric=True)

    assert len(results) == 2
    assert round(results[0][0]) == 100
    assert round(results[0][1]) == 10
    assert round(results[0][2]) == 5
    assert round(results[0][3]) == 5
    assert round(results[0][4]) == 1

    data_x = np.arange(0, 10, 0.1)
    data_y = np.arange(0, 10, 0.1)
    data_x, data_y = np.meshgrid(data_x, data_y)
    data_z = plc.two_d_gaussian(data_x, data_y, 100, 10, 5, 5, 3, 1, np.pi/4) + np.random.normal(0, 0.1, data_x.shape)
    errors = np.sqrt(data_z)

    results = plc.fit_two_d_gaussian(data_x, data_y, data_z, errors=errors,
                                     point_xy=(5, 5), norm=100, sigma=1, floor=10, theta=np.pi/4)

    assert len(results) == 2
    assert round(results[0][0]) == 100
    assert round(results[0][1]) == 10
    assert round(results[0][2]) == 5
    assert round(results[0][3]) == 5
    assert round(results[0][4]) == 3
    assert round(results[0][5]) == 1
    assert round(results[0][6]) == 1


def test_find_single_star_wide_frame():

    y, x = np.mgrid[0:100, 0:300] + 0.5
    frame = np.random.default_rng(0).normal(1000, 10, (100, 300))
    frame += 5000 * np.exp(-0.5 * ((x - 250.3) ** 2 + (y - 50.2) ** 2) / 4)

    star = plc.find_single_star(frame, 250, 50)
    assert star is not None
    assert abs(star[0] - 250.3) < 0.1 and abs(star[1] - 50.2) < 0.1


def test_fit_two_d_gaussian_major_axis():

    y, x = np.mgrid[0:60, 0:60] + 0.5
    for theta in [-0.6, 0.3]:
        data = plc.two_d_gaussian(x, y, 100, 10, 30, 31, 2, 5, theta)
        popt, pcov = plc.fit_two_d_gaussian(x, y, data)
        assert popt[4] >= popt[5]
        assert np.allclose(plc.two_d_gaussian(x, y, *popt), data, atol=1e-3)
