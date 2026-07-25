#displacement
r = 
azi = 
elev = 
disp = np.array([r*np.cos(azi),r*np.sin(azi),r*np.sin(elev)])

# better paddy
little_size = float
big_size = float
little_pix = int
big_pix = int(np.round(little_pix * (big_size/little_size),0))
BIG = 

def paddy(orbital, r, azi, elev):
    disp = np.array([r*np.cos(azi),r*np.sin(azi),r*np.sin(elev)])
    disp_pix = int(np.round(disp * little_pix / little_size),0)
    return np.pad(orbital, (
        ((big_pix - little_pix)/2 + disp_pix[0],(big_pix - little_pix)/2 - disp_pix[0]),
        ((big_pix - little_pix)/2 + disp_pix[1],(big_pix - little_pix)/2 - disp_pix[1]),
        ((big_pix - little_pix)/2 + disp_pix[2],(big_pix - little_pix)/2 - disp_pix[2])
        ))

