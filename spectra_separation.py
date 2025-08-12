from pyteomics import mzxml
import os
import shutil
import pickle
import concurrent.futures
import time
import numpy as np
import json


def separate(tuple_bag):
    """
    Separate the spectra by CID and ETD type. And merge the peaks within the MS tolerance
    :param tuple_bag:
    """
    file_name, output, activation_type, tol1, tol2, ratio = tuple_bag  # tol unit is ppm

    print(f"📂 Processing file: {file_name}")
    print(f"📄 Using Hardklor output: {output}")
    print(f"Activation Type: {activation_type}")
    
    with mzxml.read(file_name) as spectra:
         CID, ETD = set(), set()
         for spectrum in spectra:
            if spectrum['msLevel'] == 2:
                pmz = spectrum['precursorMz'][0]
                activation = pmz.get('activationMethod', activation_type[0])
                scan_num = int(spectrum['num'])
                if activation == activation_type[0]:
                    CID.add(scan_num)
                elif activation == activation_type[1]:
                    ETD.add(scan_num)

    print(f"📊 Total CID Spectra Detected: {len(CID)}")
    print(f"📊 Total ETD Spectra Detected: {len(ETD)}")
    print(f"📜 CID Spectra Scan Numbers: {sorted(list(CID))[:10]}")  # Print first 10 CID scans
    print(f"📜 ETD Spectra Scan Numbers: {sorted(list(ETD))[:10]}")  # Print first 10 ETD scans

    with open(output, 'r') as lines:  # output is the hardklor deconvolution (hk) file path
        CID_spectra = dict()
        ETD_spectra = dict()  # scan:{'mass': float, 'peaks':[(mass1, intensity1),(mass2, intensity2),...]}
        CIDETD_spectrum = []
        for line in lines:
            new_line = line.split()
            if not new_line:
                continue

            if new_line[0] == 'S':
                if CIDETD_spectrum:
                    scan_id = CIDETD_spectrum[1]  # already int
                    if scan_id in CID:
                        CID_spectra[scan_id] = {'mz': CIDETD_spectrum[3], 'mass': CIDETD_spectrum[0],
                                                           'charge': CIDETD_spectrum[4], 'peaks': CIDETD_spectrum[2]}
                        # {scan:{'mz':m/z, 'mass':mass, 'peaks':[(peak1, intensity1),(peak2, intensity2)]}}
                    elif scan_id in ETD:
                        ETD_spectra[scan_id] = {'mz': CIDETD_spectrum[3], 'mass': CIDETD_spectrum[0],
                                                           'charge': CIDETD_spectrum[4], 'peaks': CIDETD_spectrum[2]}
                CIDETD_spectrum = [round(float(new_line[4]), 3), int(new_line[1]), [], round(float(new_line[6]), 3),
                                   int(new_line[5])]
                # make sure mass decimal is 4
                # [precursor mass, scan, empty peak list (mass, intensity), mz]
            else:
                CIDETD_spectrum[2].append((round(float(new_line[1]), 3), int(new_line[3])))
                # make sure mass decimal is 4
                # expand peak list with (mass, intensity) tuple
        if CIDETD_spectrum:
            scan_id = CIDETD_spectrum[1]
            if scan_id in CID:
                  CID_spectra[scan_id] = {'mz': CIDETD_spectrum[3], 'charge': CIDETD_spectrum[4],
                                               'mass': CIDETD_spectrum[0], 'peaks': CIDETD_spectrum[2]}
            # {scan:{'mz':m/z, 'mass':mass, 'peaks':[(peak1, intensity1),(peak2, intensity2)]}}
            elif scan_id in ETD:
               ETD_spectra[CIDETD_spectrum[1]] = {'mz': CIDETD_spectrum[3], 'charge': CIDETD_spectrum[4],
                                               'mass': CIDETD_spectrum[0], 'peaks': CIDETD_spectrum[2]}
        
        print(f"🔬 CID Spectra Found: {len(CID_spectra)}")
        print(f"🔬 ETD Spectra Found: {len(ETD_spectra)}")

    pair_wise = []  # [{'mass':xxx, 'charge': xxx, 'CID_scan':xxx, 'CID_peaks':[(mass1,intensity1),(mass2,intensity2)],
    # 'ETD_peaks:[(mass1,intensity1),(mass2,intensity2)]}]

    for cid in CID_spectra.keys():  # cid is int
        etd_candidates_scan = [s for s in range(cid - 10, cid + 10) if s in ETD]
        etd_candidates = [
            ETD_spectra[s] for s in etd_candidates_scan
            if np.isclose(ETD_spectra[s]['mass'], CID_spectra[cid]['mass'], rtol=ppm1)
            and np.isclose(ETD_spectra[s]['mz'], CID_spectra[cid]['mz'], rtol=ppm1)
        ]

        if len(etd_candidates) == 1 and \
                len(CID_spectra[cid]['peaks']) >= max(4, int(CID_spectra[cid]['mass'] / 111) * 2 * ratio) and \
                len(etd_candidates[0]['peaks']) > max(1, int(CID_spectra[cid]['mass'] / 111) * 2 * ratio):
            # add paired CID ETD spectrum
            # the average amino acid mass is 111 Da, require a minimum 4 peaks in each CID spectrum because of 4 markers
            # but not require ETD spectrum with at least 4 peaks

            '''merge the mass with different charges first'''
            CID_peaks = sorted(CID_spectra[cid]['peaks'])
            merged_CID = [CID_peaks[0]]
            for cid_idx in range(1, len(CID_peaks)):
                if np.isclose(merged_CID[-1][0], CID_peaks[cid_idx][0], rtol=ppm2):
                    weighted_mass = (merged_CID[-1][0] * merged_CID[-1][1] + CID_peaks[cid_idx][0] *
                                     CID_peaks[cid_idx][1]) / (merged_CID[-1][1] + CID_peaks[cid_idx][1])
                    sum_intensity = merged_CID[-1][1] + CID_peaks[cid_idx][1]
                    merged_CID[-1] = (round(weighted_mass, 3), sum_intensity)
                else:
                    merged_CID.append((CID_peaks[cid_idx][0], CID_peaks[cid_idx][1]))
            ETD_peaks = sorted(etd_candidates[0]['peaks'])
            merged_ETD = [ETD_peaks[0]]
            for etd_idx in range(1, len(ETD_peaks)):
                if np.isclose(merged_ETD[-1][0], ETD_peaks[etd_idx][0], rtol=ppm2):
                    weighted_mass = (merged_ETD[-1][0] * merged_ETD[-1][1] + ETD_peaks[etd_idx][0] *
                                     ETD_peaks[etd_idx][1]) / (merged_ETD[-1][1] + ETD_peaks[etd_idx][1])
                    sum_intensity = merged_ETD[-1][1] + ETD_peaks[etd_idx][1]
                    merged_ETD[-1] = (round(weighted_mass, 3), sum_intensity)
                else:
                    merged_ETD.append((ETD_peaks[etd_idx][0], ETD_peaks[etd_idx][1]))
            pair_wise.append({'mass': CID_spectra[cid]['mass'], 'CID_scan': cid, 'charge': CID_spectra[cid]['charge'],
                              'CID_peaks': merged_CID, 'ETD_peaks': merged_ETD})  # sort peaks by their mass

        elif len(etd_candidates) == 0 and \
                len(CID_spectra[cid]['peaks']) >= max(4, int(CID_spectra[cid]['mass'] / 111) * 2 * ratio):
            # add single CID spectrum
            # the average amino acid mass is 111 Da, require a minimum 4 peaks in each CID spectrum because of 4 markers
            CID_peaks = sorted(CID_spectra[cid]['peaks'])
            merged_CID = [CID_peaks[0]]
            for cid_idx in range(1, len(CID_peaks)):
                if np.isclose(merged_CID[-1][0], CID_peaks[cid_idx][0], rtol=ppm2):
                    weighted_mass = (merged_CID[-1][0] * merged_CID[-1][1] + CID_peaks[cid_idx][0] *
                                     CID_peaks[cid_idx][1]) / (merged_CID[-1][1] + CID_peaks[cid_idx][1])
                    sum_intensity = merged_CID[-1][1] + CID_peaks[cid_idx][1]
                    merged_CID[-1] = (round(weighted_mass, 3), sum_intensity)
                else:
                    merged_CID.append((CID_peaks[cid_idx][0], CID_peaks[cid_idx][1]))
            pair_wise.append({'mass': CID_spectra[cid]['mass'], 'CID_scan': cid, 'charge': CID_spectra[cid]['charge'],
                              'CID_peaks': merged_CID, 'ETD_peaks': None})  # sort peaks by their mass
    
    print(f"📊 Final pair_wise length: {len(pair_wise)}")
    if len(pair_wise) == 0:
        print("⚠️ WARNING: No valid CID-ETD pairs found. Check Hardklor output and input parameters.")
        print(f"🔎 CID Spectra Found: {len(CID_spectra)}")
        print(f"🔎 ETD Spectra Found: {len(ETD_spectra)}")
    
    base = os.path.splitext(os.path.basename(file_name))[0]
    output_pkl = os.path.join("data", "pickled_pair_wise", f"{base}.pkl")

    #output_pkl = os.path.join("data", "pickled_pair_wise", f"{file_name.split('/')[-1].split('.')[0]}.pkl")
    print(f"💾 Attempting to save .pkl file: {output_pkl}")

    # Ensure directory exist
    os.makedirs(os.path.dirname(output_pkl), exist_ok=True)

    # Save file
    with open(output_pkl, 'wb') as pickout:
        pickle.dump(pair_wise, pickout)

    # Explicit check if the file exists
    if os.path.exists(output_pkl):
        print(f"✅ Successfully saved: {output_pkl}")
    else:
        print(f"❌ ERROR: File was NOT saved: {output_pkl}")

    del pair_wise


if __name__ == '__main__':
    with open('ECLPF_conf', 'r') as conf_file:
        conf = json.load(conf_file)
    TOLERANCE1 = conf['ms1_tol']  # this is for the use of merge ETD, CID spectra
    TOLERANCE2 = conf['ms2_tol']  # this is for the use of same fragment with different charges, we merge them together
    ppm1 = TOLERANCE1 * 1e-6
    ppm2 = TOLERANCE2 * 1e-6
    PEAK_RATIO = 0  # require peak ratio with at least proportion for CID and ETD spectra (domain [0,1])
    #os.chdir('data/')
    Activation_Type = conf['activation_type']
    for ele in conf['data_path']:
        if ' ' in ele:
            print('space contains')
            quit()
    File_name = [name.split('/')[-1] for name in conf['data_path']]
    print(File_name)

    Output = [r'/Users/wenpingzou/Desktop/DS-internship/ECL-PF/data/hardklor_result/{}'.format(name.replace('mzXML', 'txt')) for name in File_name]
    print(Output)
    hardklor_isExists = os.path.exists('/Users/wenpingzou/Desktop/DS-internship/ECL-PF/data/hardklor_result')
    pairwise_isExists = os.path.exists('/Users/wenpingzou/Desktop/DS-internship/ECL-PF/data/pickled_pair_wise')
    if pairwise_isExists:
        shutil.rmtree('/Users/wenpingzou/Desktop/DS-internship/ECL-PF/data/pickled_pair_wise')
        time.sleep(2)
        os.mkdir('/Users/wenpingzou/Desktop/DS-internship/ECL-PF/data/pickled_pair_wise')
    else:
        os.mkdir('/Users/wenpingzou/Desktop/DS-internship/ECL-PF/data/pickled_pair_wise')

    if hardklor_isExists:
        shutil.rmtree('/Users/wenpingzou/Desktop/DS-internship/ECL-PF/data/hardklor_result')
        time.sleep(2)
        os.mkdir('/Users/wenpingzou/Desktop/DS-internship/ECL-PF/data/hardklor_result')
    else:
        os.mkdir('/Users/wenpingzou/Desktop/DS-internship/ECL-PF/data/hardklor_result')

    '''Use Hardklor to de-charge and generate txt file'''
    with open('/Users/wenpingzou/Desktop/DS-internship/ECL-PF/data/Hardklor.conf') as f:
        param = f.read()

    print("📄 Attempting to write parameter.conf...")  # <-- Debugging
    print("➡️ Input file paths:", conf['data_path'])
    print("➡️ Output file paths:", Output)
    print("📝 param content length before writing:", len(param))

    
    param_path = "/Users/wenpingzou/Desktop/DS-internship/ECL-PF/data/parameter.conf"
    with open(param_path, 'w') as f:
        f.write(param)
        for i, inpath in enumerate(conf['data_path']):
            f.write("\n{} {}".format(inpath.replace('\\','/'), Output[i]))

    print("📂 parameter.conf exists?", os.path.exists(param_path))

    hardklor_bin = "/Users/wenpingzou/Desktop/DS-internship/ECL-PF/hardklor_dir/hardklor"
    hardklor_cmd = f'"{hardklor_bin}" "{param_path}"'
    print(f"Running Hardklor: {hardklor_cmd}")
    os.system(hardklor_cmd)



    #os.remove('parameter.conf')
    args = []

    print('Converting results...')
    for i in range(len(conf['data_path'])):
        args.append((conf['data_path'][i], Output[i], Activation_Type, ppm1, ppm2, PEAK_RATIO))

    with concurrent.futures.ProcessPoolExecutor(max_workers=2) as executor:
        a = executor.map(separate, args)

    print('Done!')
