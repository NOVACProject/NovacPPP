#include <PPPLib/File/SetupFileReader.h>
#include <SpectralEvaluation/Exceptions.h>
#include <PPPLib/Logging.h>
#include <cstring>

using namespace FileHandler;
using namespace novac;

static char start = 's';

void CSetupFileReader::ReadSetupFile(const novac::CString& filename, Configuration::CNovacPPPConfiguration& setup)
{
    // 1. Open the file
    if (!Open(filename))
    {
        std::string message = std::string("Failed to open setup file for reading: '") + filename.std_str() + std::string("'");
        m_log.Error(message);
        throw novac::FileIoException(message);
    }

    // parse the file, one line at a time.
    szToken = &start;
    while (szToken != nullptr)
    {
        szToken = NextToken();

        // no use to parse empty lines
        if (szToken == nullptr || strlen(szToken) < 3)
            continue;

        //* Look for the xml tag 'instrument' and use Parse_Instrument and Parse_Location to read serial number and location to object 'setup' */
        if (novac::Equals(szToken, "instrument", 9))
        {
            Configuration::CInstrumentConfiguration instrument;
            Parse_Instrument(instrument);
            setup.m_instrument.push_back(instrument);
            continue;
        }


    }//end while

    Close();
}

void CSetupFileReader::Parse_Instrument(Configuration::CInstrumentConfiguration& instr)
{
    // parse the file, one line at a time.
    szToken = &start;
    while (szToken != nullptr)
    {
        szToken = NextToken();

        // no use to parse empty lines
        if (szToken == nullptr || strlen(szToken) < 3)
            continue;

        if (novac::Equals(szToken, "/instrument", 11))
        {
            return;
        }

        if (novac::Equals(szToken, "serial", 6))
        {
            Parse_StringItem("/serial", instr.m_serial);
            continue;
        }
        if (novac::Equals(szToken, "location", 8))
        {
            Parse_Location(instr.m_location);
        }
    }
}

// Parse for location area and store in the LocationConfiguration object
void CSetupFileReader::Parse_Location(Configuration::CLocationConfiguration& loc)
{

    Configuration::CInstrumentLocation location;

    // parse the file, one line at a time.
    szToken = &start;
    while (szToken != nullptr)
    {
        szToken = NextToken();

        // no use to parse empty lines
        if (szToken == nullptr || strlen(szToken) < 3)
            continue;

        if (novac::Equals(szToken, "/location", 9))
        {
            // insert the information that we have into the array and return.
            loc.InsertLocation(location);
            return;
        }

        if (novac::Equals(szToken, "name", 4))
        {
            Parse_StringItem("/name", location.m_locationName);
            continue;
        }
        if (novac::Equals(szToken, "latitude", 8))
        {
            Parse_FloatItem("/latitude", location.m_latitude);
            continue;
        }
        if (Equals(szToken, "longitude", 9))
        {
            Parse_FloatItem("/longitude", location.m_longitude);
            continue;
        }
        if (Equals(szToken, "altitude", 8))
        {
            Parse_IntItem("/altitude", location.m_altitude);
            continue;
        }
        if (Equals(szToken, "compass", 7))
        {
            Parse_FloatItem("/compass", location.m_compass);
            continue;
        }
        if (Equals(szToken, "coneangle", 9))
        {
            Parse_FloatItem("/coneangle", location.m_coneangle);
            continue;
        }
        if (Equals(szToken, "tilt", 4))
        {
            Parse_FloatItem("/tilt", location.m_tilt);
            continue;
        }
        if (Equals(szToken, "type", 4))
        {
            Parse_IntItem("/type", (int&)location.m_instrumentType);
            continue;
        }
        if (Equals(szToken, "spectrometerModel", 17))
        {
            SpectrometerModel newSpectrometer;
            Parse_CustomSpectrometer(newSpectrometer);
            if (!newSpectrometer.IsUnknown())
            {
                CSpectrometerDatabase::GetInstance().AddModel(newSpectrometer);
            }
            continue;
        }
        if (Equals(szToken, "spec", 4))
        {
            Parse_StringItem("/spec", location.m_spectrometerModel);
            continue;
        }
        if (Equals(szToken, "volcano", 7))
        {
            Parse_StringItem("/volcano", location.m_volcano);
            continue;
        }
        if (Equals(szToken, "time_from", 9))
        {
            Parse_Date("/time_from", location.m_validFrom);
            continue;
        }
        if (Equals(szToken, "time_to", 7))
        {
            Parse_Date("/time_to", location.m_validTo);
            continue;
        }
    }
}

void CSetupFileReader::Parse_CustomSpectrometer(SpectrometerModel& model)
{
    // parse the file, one line at a time.
    szToken = &start;
    while (szToken != nullptr)
    {
        szToken = NextToken();

        // no use to parse empty lines
        if (szToken == nullptr || strlen(szToken) < 3)
            continue;

        if (novac::Equals(szToken, "/spectrometerModel", 8))
        {
            return;
        }

        if (novac::Equals(szToken, "name", 4))
        {
            Parse_StringItem("/name", model.modelName);
            continue;
        }

        if (novac::Equals(szToken, "maxIntensity", 12))
        {
            Parse_FloatItem("/maxIntensity", model.maximumIntensityForSingleReadout);
            continue;
        }

        if (novac::Equals(szToken, "numberOfPixels", 14))
        {
            Parse_IntItem("/numberOfPixels", model.numberOfPixels);
            continue;
        }
    }
}